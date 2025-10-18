#!/usr/bin/env Rscript

# Biodiversity (PD, FD), Climate Velocity, EDGE2/FDGE, and Spatial Prioritization Pipeline
# - Grid: 0.5° x 0.5° planning units (global WGS84)
# - PD: picante::pd using species-by-PU community matrix and phylogeny
# - FD: FRic via FD::dbFD and functional distinctiveness (alpha_f) per species
# - Climate velocity: computed per scenario using VoCC (preferred) or a fallback gradient method
# - EDGE2/FDGE: species-level and then aggregated to PUs
# - Prioritization: prioritizr combining PD, FRic, EDGE2, FDGE, and climate velocity (low values prefered)
# - Validation: sensitivity across SSPs and Spearman correlations among indices

suppressPackageStartupMessages({
  requireNamespace("tidyverse", quietly = TRUE)
  requireNamespace("terra", quietly = TRUE)
  requireNamespace("sf", quietly = TRUE)
  requireNamespace("ape", quietly = TRUE)
  requireNamespace("picante", quietly = TRUE)
  requireNamespace("FD", quietly = TRUE)
  requireNamespace("cluster", quietly = TRUE) # for daisy (Gower)
  requireNamespace("funrar", quietly = TRUE)
  requireNamespace("prioritizr", quietly = TRUE)
  requireNamespace("raster", quietly = TRUE) # for VoCC compatibility
  # Optional / try: VoCC for climate velocity
  voCC_available <- requireNamespace("VoCC", quietly = TRUE)
})

library(tidyverse)
library(terra)
library(sf)
library(ape)
library(picante)
library(FD)
library(cluster)
library(funrar)
library(prioritizr)
library(raster)

# -------------------------
# Configuration
# -------------------------
options(stringsAsFactors = FALSE)

# Input paths (adjust to your data layout)
paths <- list(
  phylogeny = "data/phylogeny/tree.tre",             # Newick phylogeny
  traits = "data/traits/traits.csv",                  # CSV: species, trait1, trait2, ...
  extinction = "data/extinction/extinction_risk.csv", # CSV: species, GE2 or iucn_category
  community_csv = "data/community/community.csv",     # Optional CSV: pu_id, species, presence (1/0)
  ranges_dir = "data/distributions/",                 # Optional dir with per-species polygons (e.g., shapefiles/geojson)
  human_impact = "data/anthropogenic/hfp.tif",        # Optional raster: human footprint / cost layer
  climate = list(
    ssp126 = list(
      files = list.files("data/climate/SSP126", pattern = "\\.nc$", full.names = TRUE),
      varname = "tos" # example: SST variable name in NetCDF (adjust)
    ),
    ssp245 = list(
      files = list.files("data/climate/SSP245", pattern = "\\.nc$", full.names = TRUE),
      varname = "tos"
    ),
    ssp585 = list(
      files = list.files("data/climate/SSP585", pattern = "\\.nc$", full.names = TRUE),
      varname = "tos"
    )
  )
)

# Output directory
out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Grid definition (0.5° global grid)
pu_grid <- rast(xmin = -180, xmax = 180, ymin = -90, ymax = 90,
                resolution = 0.5, crs = "EPSG:4326")
pu_cells <- cells(pu_grid)
pu_df <- as.data.frame(xyFromCell(pu_grid, pu_cells)) %>%
  mutate(pu_id = pu_cells) %>%
  select(pu_id, x, y)

# Helper: ensure species names consistent across inputs
standardize_species <- function(x) {
  x %>% str_replace_all(" ", "_") %>% str_replace_all("[^A-Za-z0-9_]", "")
}

# -------------------------
# Data ingestion
# -------------------------
# 1) Phylogeny
stopifnot(file.exists(paths$phylogeny))
phylo <- read.tree(paths$phylogeny)
phylo$tip.label <- standardize_species(phylo$tip.label)

# 2) Traits
stopifnot(file.exists(paths$traits))
traits_raw <- read.csv(paths$traits)
colnames(traits_raw)[1] <- "species"
traits_raw$species <- standardize_species(traits_raw$species)
# Keep only species with traits and in phylogeny
traits <- traits_raw %>% filter(species %in% phylo$tip.label)
rownames(traits) <- traits$species
traits <- traits %>% select(-species)

# Handle trait types: numeric vs categorical
# - Convert character/factor to factors for Gower
traits <- traits %>% mutate(across(where(is.character), as.factor))

# 3) Extinction risk: expect either GE2 numeric or iucn_category string
stopifnot(file.exists(paths$extinction))
ext_raw <- read.csv(paths$extinction)
colnames(ext_raw)[1] <- "species"
ext_raw$species <- standardize_species(ext_raw$species)

if (!"GE2" %in% colnames(ext_raw)) {
  if ("iucn_category" %in% colnames(ext_raw)) {
    # Map IUCN categories to GE-like scores (0..4). Adjust as needed.
    map_ge <- c(LC = 0, NT = 1, VU = 2, EN = 3, CR = 4, DD = 1)
    ext_raw <- ext_raw %>% mutate(GE2 = map_ge[as.character(iucn_category)])
  } else {
    stop("Provide either GE2 or iucn_category in extinction_risk.csv")
  }
}

ext <- ext_raw %>% select(species, GE2) %>% mutate(GE2 = as.numeric(GE2))

# 4) Community matrix (species x PU)
# Preference order: use provided community.csv; else build from species range polygons
build_comm_from_ranges <- function(ranges_dir, pu_grid) {
  stopifnot(dir.exists(ranges_dir))
  files <- list.files(ranges_dir, pattern = "\\.(shp|gpkg|geojson|json)$", full.names = TRUE)
  if (length(files) == 0) {
    stop("No range polygon files found in ", ranges_dir)
  }
  comm_list <- list()
  for (f in files) {
    sp_name <- tools::file_path_sans_ext(basename(f)) %>% standardize_species()
    # Read geometry
    suppressWarnings({
      vec <- tryCatch(
        {
          if (grepl("\\.shp$", f)) sf::read_sf(f)
          else sf::read_sf(f)
        }, error = function(e) NULL)
    })
    if (is.null(vec)) next
    # Ensure CRS
    if (sf::st_is_longlat(vec) == FALSE) vec <- sf::st_transform(vec, 4326)
    # Rasterize to PU grid
    v <- terra::vect(vec)
    r <- rasterize(v, pu_grid, field = 1, fun = "max", background = 0)
    cells_present <- which(values(r) == 1)
    if (length(cells_present) > 0) {
      comm_list[[sp_name]] <- tibble(pu_id = cells_present, presence = 1L)
    }
  }
  # Combine into long table species-by-pu
  if (length(comm_list) == 0) stop("Ranges could not be read or rasterized.")
  long_df <- imap_dfr(comm_list, ~ mutate(.x, species = .y)) %>%
    as_tibble()
  # Pivot to wide community matrix: rows=PU, cols=species
  comm <- long_df %>%
    distinct(pu_id, species, .keep_all = TRUE) %>%
    mutate(presence = pmin(presence, 1L)) %>%
    pivot_wider(id_cols = pu_id, names_from = species, values_from = presence, values_fill = 0L) %>%
    arrange(pu_id)
  comm
}

if (file.exists(paths$community_csv)) {
  message("Reading community matrix from ", paths$community_csv)
  community_long <- read.csv(paths$community_csv)
  # Expect columns: pu_id, species, presence
  community_long$species <- standardize_species(community_long$species)
  comm <- community_long %>%
    group_by(pu_id, species) %>% summarize(presence = as.integer(any(presence > 0)), .groups = "drop") %>%
    pivot_wider(id_cols = pu_id, names_from = species, values_from = presence, values_fill = 0L) %>%
    arrange(pu_id)
} else {
  message("Building community matrix from range polygons in ", paths$ranges_dir)
  comm <- build_comm_from_ranges(paths$ranges_dir, pu_grid)
}

# Keep only species present in both community and phylogeny and traits
species_all <- intersect(colnames(comm)[-1], phylo$tip.label) %>% intersect(rownames(traits))
comm <- comm %>% select(pu_id, all_of(species_all))
phylo <- keep.tip(phylo, species_all)
traits <- traits[species_all, , drop = FALSE]

# -------------------------
# 1) Phylogenetic Diversity (PD)
# -------------------------
# picante::pd expects a community matrix with rows=sites, cols=species
community_mat <- comm %>% select(-pu_id) %>% as.data.frame()
rownames(community_mat) <- comm$pu_id
pd_res <- picante::pd(samp = community_mat, tree = phylo, include.root = TRUE)
# pd_res has SR and PD columns; rownames are pu_id
pd_tbl <- pd_res %>% as_tibble(rownames = "pu_id") %>% mutate(pu_id = as.integer(pu_id))
write.csv(pd_tbl, file.path(out_dir, "pd_per_pu.csv"), row.names = FALSE)

# -------------------------
# 2) Functional Diversity (FRic) and Functional Distinctiveness (alpha_f)
# -------------------------
# Gower distances for mixed traits
traits_dist <- cluster::daisy(traits, metric = "gower")
# dbFD requires species-by-site as columns=species, rows=sites (same as community_mat)
fd <- FD::dbFD(x = as.matrix(traits), a = community_mat,
               calc.FRic = TRUE, m = "max", stand.x = TRUE, calc.FDiv = FALSE, calc.FGR = FALSE)
# FRic per PU
fric_tbl <- tibble(pu_id = as.integer(rownames(fd$FRic)), FRic = as.numeric(fd$FRic))
write.csv(fric_tbl, file.path(out_dir, "fric_per_pu.csv"), row.names = FALSE)

# Functional distinctiveness alpha_f per species (global): mean Gower distance to all others
# Alternative: funrar::distinctiveness to compute assemblage-level values; here we compute global uniqueness
traits_dist_mat <- as.matrix(traits_dist)
alpha_f <- rowMeans(traits_dist_mat, na.rm = TRUE)
alpha_f_tbl <- tibble(species = names(alpha_f), alpha_f = as.numeric(alpha_f))
write.csv(alpha_f_tbl, file.path(out_dir, "alpha_f_per_species.csv"), row.names = FALSE)

# -------------------------
# 3) Climate Velocity per scenario
# -------------------------
# Helper: compute climate velocity using VoCC if available; else fallback
compute_velocity_vocc <- function(nc_files) {
  # Read NetCDF with raster::stack for VoCC compatibility
  st <- raster::stack(nc_files)
  # Assumes layers are time-ordered; VoCC will compute local velocity (km/yr)
  # By default, VoCC::vocc computes forward velocity using spatial and temporal gradients
  v <- VoCC::vocc(st, time = 1:nlayers(st))
  # v is a RasterStack with velocity components; we extract speed (mag)
  if ("VoCC" %in% .packages(all.available = TRUE)) {
    # Some versions provide magnitude in first layer; if not, compute from u,v
    if (nlayers(v) >= 3) {
      # Assuming layers: magnitude, u, v
      vs <- v[[1]]
    } else if (nlayers(v) == 2) {
      vs <- sqrt(v[[1]]^2 + v[[2]]^2)
    } else {
      stop("Unexpected number of layers from VoCC::vocc")
    }
  } else {
    stop("VoCC not available at runtime in this session.")
  }
  terra::rast(vs)
}

# Fallback gradient-based method (approximate): ratio of temporal trend (degC/yr) to spatial gradient (degC/km)
compute_velocity_fallback <- function(nc_files) {
  st <- terra::rast(nc_files)
  # 1) Temporal trend per cell via simple linear regression on index (year assumed equally spaced)
  years <- seq_len(nlyr(st))
  trend_fun <- function(y) {
    if (all(is.na(y))) return(NA_real_)
    tt <- tryCatch({coef(lm(y ~ years))[2]}, error = function(e) NA_real_)
    as.numeric(tt)
  }
  temporal_trend <- terra::app(st, trend_fun)
  # 2) Spatial gradient magnitude on baseline climatology (mean of first 10 layers or overall mean)
  clim_mean <- mean(st)
  # Project to equal-area (meters) for gradient
  ea <- terra::project(clim_mean, "EPSG:6933")
  # Compute slope in units of rad; convert to degC per m using terrain output if possible
  # terra::terrain 'slope' returns rise/run; multiply by 1 to keep units of degC per m
  slope <- terra::terrain(ea, v = "slope", unit = "radians", neighbors = 8)
  # Convert slope radians to rise/run: tan(slope) ~ rise/run -> approx gradient magnitude
  grad_mag <- tan(slope) # degC per meter
  grad_mag_km <- grad_mag * 1000 # degC per km
  # Reproject back to WGS84
  grad_wgs84 <- terra::project(grad_mag_km, crs(st))
  # Velocity (km/yr)
  vel <- abs(temporal_trend) / grad_wgs84
  vel
}

compute_velocity <- function(nc_files, prefer_vocc = TRUE) {
  if (length(nc_files) == 0) {
    warning("No climate files provided; returning empty raster")
    return(pu_grid * NA)
  }
  if (prefer_vocc && voCC_available) {
    out <- tryCatch({ compute_velocity_vocc(nc_files) }, error = function(e) NULL)
    if (!is.null(out)) return(out)
  }
  compute_velocity_fallback(nc_files)
}

velocity_rasters <- list()
for (scen in names(paths$climate)) {
  message("Computing climate velocity for ", scen)
  vel <- compute_velocity(paths$climate[[scen]]$files, prefer_vocc = TRUE)
  # Aggregate or resample to PU grid if needed
  if (!compareGeom(vel, pu_grid, stopOnError = FALSE)) {
    vel <- terra::resample(vel, pu_grid, method = "bilinear")
  }
  velocity_rasters[[scen]] <- vel
  writeRaster(vel, file.path(out_dir, paste0("climate_velocity_", scen, ".tif")), overwrite = TRUE)
}

# Summarize velocity per PU as table
velocity_tbl <- pu_df
for (scen in names(velocity_rasters)) {
  v <- velocity_rasters[[scen]]
  velocity_tbl[[paste0("vel_", scen)]] <- terra::values(v)[velocity_tbl$pu_id]
}
write.csv(velocity_tbl, file.path(out_dir, "climate_velocity_per_pu.csv"), row.names = FALSE)

# -------------------------
# 4) Species Protection Indices: EDGE2 and FDGE
# -------------------------
# ED2: evolutionary distinctiveness (equal splits); if you require a specific ED2 variant, adjust here
ed <- picante::evol.distinct(phylo, type = "equal.splits") %>% as_tibble()
colnames(ed) <- c("species", "ED2")
ed$species <- standardize_species(ed$species)

# Merge GE2
edge2_tbl <- ed %>% left_join(ext, by = "species") %>%
  mutate(GE2 = replace_na(GE2, 0)) %>%
  mutate(EDGE2 = log(ED2 + 1) + GE2 * log(2))

# FDGE: combine functional distinctiveness (alpha_f) with extinction risk (GE2)
fdge_tbl <- alpha_f_tbl %>% left_join(ext, by = "species") %>%
  mutate(GE2 = replace_na(GE2, 0)) %>%
  mutate(FDGE = log(alpha_f + 1) + GE2 * log(2))

write.csv(edge2_tbl, file.path(out_dir, "edge2_per_species.csv"), row.names = FALSE)
write.csv(fdge_tbl, file.path(out_dir, "fdge_per_species.csv"), row.names = FALSE)

# Aggregate species-level EDGE2/FDGE to PUs using community matrix
species_in_comm <- colnames(comm)[-1]
edge2_per_pu <- comm %>%
  pivot_longer(-pu_id, names_to = "species", values_to = "presence") %>%
  filter(presence > 0) %>%
  left_join(edge2_tbl, by = "species") %>%
  group_by(pu_id) %>%
  summarize(EDGE2_sum = sum(EDGE2, na.rm = TRUE), EDGE2_mean = mean(EDGE2, na.rm = TRUE), .groups = "drop")
fdge_per_pu <- comm %>%
  pivot_longer(-pu_id, names_to = "species", values_to = "presence") %>%
  filter(presence > 0) %>%
  left_join(fdge_tbl, by = "species") %>%
  group_by(pu_id) %>%
  summarize(FDGE_sum = sum(FDGE, na.rm = TRUE), FDGE_mean = mean(FDGE, na.rm = TRUE), .groups = "drop")

write.csv(edge2_per_pu, file.path(out_dir, "edge2_per_pu.csv"), row.names = FALSE)
write.csv(fdge_per_pu, file.path(out_dir, "fdge_per_pu.csv"), row.names = FALSE)

# -------------------------
# 5) Spatial Conservation Prioritization
# -------------------------
# Build planning unit layer and features for prioritizr
pu_r <- pu_grid
values(pu_r) <- pu_cells
pu_v <- as.points(pu_r) |> st_as_sf()
pu_v <- pu_v %>% mutate(pu_id = as.integer(pu_r[])) %>% select(pu_id, geometry)

# Feature rasters: map PD, FRic, EDGE2_sum, FDGE_sum to raster
join_index_tbl <- pu_df %>% select(pu_id)
pu_pd <- join_index_tbl %>% left_join(pd_tbl, by = "pu_id") %>% pull(PD)
pu_fric <- join_index_tbl %>% left_join(fric_tbl, by = "pu_id") %>% pull(FRic)
pu_edge2 <- join_index_tbl %>% left_join(edge2_per_pu, by = "pu_id") %>% pull(EDGE2_sum)
pu_fdge <- join_index_tbl %>% left_join(fdge_per_pu, by = "pu_id") %>% pull(FDGE_sum)

ras_pd <- pu_grid; values(ras_pd) <- pu_pd
ras_fric <- pu_grid; values(ras_fric) <- pu_fric
ras_edge2 <- pu_grid; values(ras_edge2) <- pu_edge2
ras_fdge <- pu_grid; values(ras_fdge) <- pu_fdge

# Cost layer: human impact or default uniform
if (file.exists(paths$human_impact)) {
  cost_r <- rast(paths$human_impact)
  if (!compareGeom(cost_r, pu_grid, stopOnError = FALSE)) cost_r <- resample(cost_r, pu_grid)
  # Normalize cost to [0,1]
  cost_vals <- values(cost_r)
  cost_vals <- (cost_vals - min(cost_vals, na.rm = TRUE)) / (max(cost_vals, na.rm = TRUE) - min(cost_vals, na.rm = TRUE))
  values(cost_r) <- cost_vals
} else {
  cost_r <- pu_grid; values(cost_r) <- 1
}

# Climate velocity (multi-scenario): take low-velocity refugia metric, e.g., mean or 25th percentile of velocity across scenarios
vel_stack <- rast(velocity_rasters) # layers named ssp126, ssp245, ssp585
vel_mean <- mean(vel_stack, na.rm = TRUE)
vel_q25 <- app(vel_stack, fun = function(...) {x <- c(...); quantile(x, 0.25, na.rm = TRUE)})
# Normalize inverse-velocity as a feature (higher is better = refugia)
inv_vel <- 1 / (vel_mean + 1e-6)
inv_vals <- values(inv_vel)
inv_vals <- (inv_vals - min(inv_vals, na.rm = TRUE)) / (max(inv_vals, na.rm = TRUE) - min(inv_vals, na.rm = TRUE))
values(inv_vel) <- inv_vals

# Stack features
feat_stack <- c(ras_pd, ras_fric, ras_edge2, ras_fdge, inv_vel)
names(feat_stack) <- c("PD", "FRic", "EDGE2", "FDGE", "Refugia")

# Build problem: maximize weighted sum under budget (e.g., top 10% area)
# Convert rasters to planning unit tibble and feature matrix
pu <- data.frame(id = pu_cells, cost = values(cost_r), geometry = NULL)
features_tbl <- as.data.frame(values(feat_stack))
colnames(features_tbl) <- names(feat_stack)

# Remove NA PUs
valid <- complete.cases(pu$cost) & apply(features_tbl, 1, function(x) any(!is.na(x)))
pu <- pu[valid, , drop = FALSE]
features_tbl <- features_tbl[valid, , drop = FALSE]

# Create problem
prob <- problem(x = pu, features = features_tbl, cost_column = "cost") %>%
  add_max_utility_objective(budget = 0.10 * nrow(pu)) %>% # select ~10% of PUs
  add_feature_weights(c(PD = 1, FRic = 1, EDGE2 = 1, FDGE = 1, Refugia = 1)) %>%
  add_binary_decisions() %>%
  add_lpsolve_solver(gap = 0.01, time_limit = 600)

sol <- solve(prob)
if (is.null(sol)) stop("Prioritization solver failed to find a solution")
solution_sel <- sol$solution_1

prior_tbl <- tibble(pu_id = pu$id, selected = as.integer(solution_sel))
write.csv(prior_tbl, file.path(out_dir, "prioritization_solution.csv"), row.names = FALSE)

# Save selection raster
sel_r <- pu_grid
values(sel_r) <- NA
values(sel_r)[valid] <- as.integer(solution_sel)
writeRaster(sel_r, file.path(out_dir, "prioritization_selection.tif"), overwrite = TRUE)

# -------------------------
# 6) Validation: Sensitivity and Correlations
# -------------------------
# Sensitivity across scenarios: pairwise Spearman rho of velocity
vel_vals <- as.data.frame(values(vel_stack)) %>% setNames(names(vel_stack))
vel_pairs <- combn(names(vel_vals), 2, simplify = FALSE)
vel_rhos <- map_dfr(vel_pairs, function(p) {
  a <- vel_vals[[p[1]]]; b <- vel_vals[[p[2]]]
  idx <- complete.cases(a, b)
  rho <- suppressWarnings(cor(a[idx], b[idx], method = "spearman"))
  tibble(pair = paste(p, collapse = " vs "), rho = rho)
})
write.csv(vel_rhos, file.path(out_dir, "sensitivity_velocity_spearman.csv"), row.names = FALSE)

# Correlations among biodiversity indices
biodiv_tbl <- pu_df %>%
  left_join(pd_tbl, by = "pu_id") %>%
  left_join(fric_tbl, by = "pu_id") %>%
  left_join(edge2_per_pu, by = "pu_id") %>%
  left_join(fdge_per_pu, by = "pu_id")

corr_vars <- biodiv_tbl %>% select(PD, FRic, EDGE2_sum, FDGE_sum)
cor_pairs <- combn(colnames(corr_vars), 2, simplify = FALSE)
biodiv_rhos <- map_dfr(cor_pairs, function(p) {
  x <- corr_vars[[p[1]]]; y <- corr_vars[[p[2]]]
  idx <- complete.cases(x, y)
  rho <- suppressWarnings(cor(x[idx], y[idx], method = "spearman"))
  tibble(pair = paste(p, collapse = " vs "), rho = rho)
})
write.csv(biodiv_rhos, file.path(out_dir, "biodiversity_spearman.csv"), row.names = FALSE)

message("\nPipeline completed. Outputs written to: ", normalizePath(out_dir))
