# ==============================================================
# Hypervolume-only bottleneck sensitivity (baseline n=300)
# Crash-proof version: runs each n_thin separately and saves outputs
# ==============================================================
# Pipeline:
#   A) Load occurrences + rasters -> extract env -> global PCA (PC1–PC3)
#   B) For each species: fit HV (Gaussian KDE) and keep hv@RandomPoints as pool
#   C) For each species: compute ONE baseline PH diagram at baseline_n and save
#   D) For each n_thin (e.g. 200, 400, 100, ...):
#        - compute replicate PH diagrams (n_rep times) per species
#        - compute bottleneck distances to the baseline diagram
#        - APPEND results to a CSV as it goes (so partial progress is kept)
#        - compute and save summaries + Wilcoxon test for that n_thin
# ==============================================================

suppressPackageStartupMessages({
  library(terra)
  library(dplyr)
  library(tidyr)
  library(hypervolume)
  library(TDAstats)
  library(TDA)  # bottleneck()
})

# -----------------------------
# Reproducibility + logging
# -----------------------------
set.seed(4000)

log_file <- "hv_bn_run_log.txt"
log_message <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
  flush.console()
}

# -----------------------------
# USER PARAMETERS
# -----------------------------
baseline_n <- 300
thin_grid  <- c(100,200,400)   # set to c(100,200,400) etc.
n_rep      <- 10            # replicates per n_thin per species

samples_per_point <- 50     # hypervolume_gaussian()
bn_dims <- c(1, 2)          # H1, H2 bottlenecks

max_species <- NULL         # e.g. 5 for debugging

# Pool behaviour: no hypervolume_thin(); pool is hv@RandomPoints.
# Optional cap if pools are massive:
pool_cap <- Inf             # set e.g. 50000 to cap; Inf = no cap

# WorldClim paths relative to the project working directory.
# Use the original layout if present, otherwise the nested download layout.
bio_path <- file.path("data", "worldclim", "bio")
if (!length(list.files(bio_path, pattern = "\\.tif$"))) {
  bio_path <- file.path("data", "worldclim", "bio_2.5m", "climate", "wc2.1_2.5m")
}
elev_path <- file.path("data", "worldclim", "elev", "elevation.tif")
if (!file.exists(elev_path)) {
  elev_candidates <- list.files(file.path("data", "worldclim"),
    pattern = "^(elevation|wc2\\.1_2\\.5m_elev)\\.tif$",
    recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(elev_candidates) != 1L) {
    stop("Expected one elevation raster under data/worldclim/; found ",
         length(elev_candidates), ". Check the WorldClim paths.")
  }
  elev_path <- elev_candidates[[1]]
}

# Output names
baseline_rds <- paste0("baseline_diagrams_n", baseline_n, ".rds")

# -----------------------------
# Helpers
# -----------------------------
cap_sample <- function(pts, n) {
  pts <- as.matrix(pts)
  storage.mode(pts) <- "double"
  if (nrow(pts) < n) return(NULL)
  pts[sample.int(nrow(pts), n, replace = FALSE), , drop = FALSE]
}

safe_ph <- function(pts, max_dim = 2) {
  if (is.null(pts) || nrow(pts) < 10) return(NULL)
  tryCatch(
    TDAstats::calculate_homology(pts, dim = max_dim, format = "cloud"),
    error = function(e) NULL
  )
}

# Robustly extract persistence diagram with cols: dimension, birth, death
as_diag_df <- function(ph) {
  if (is.null(ph)) return(NULL)
  diag <- if (is.list(ph) && !is.null(ph$diagram)) ph$diagram else ph
  diag <- as.data.frame(diag)
  if (ncol(diag) < 3) return(NULL)
  diag <- diag[, 1:3]
  colnames(diag) <- c("dimension", "birth", "death")
  diag$dimension <- as.integer(diag$dimension)
  diag$birth     <- as.numeric(diag$birth)
  diag$death     <- as.numeric(diag$death)
  diag
}

safe_bottleneck <- function(diag_base, diag_rep, dim) {
  if (is.null(diag_base) || is.null(diag_rep)) return(NA_real_)
  D1 <- diag_base[diag_base$dimension == dim, c("dimension", "birth", "death"), drop = FALSE]
  D2 <- diag_rep [diag_rep $dimension == dim, c("dimension", "birth", "death"), drop = FALSE]
  if (nrow(D1) == 0 || nrow(D2) == 0) return(NA_real_)
  tryCatch(
    TDA::bottleneck(Diag1 = as.matrix(D1), Diag2 = as.matrix(D2), dimension = dim),
    error = function(e) NA_real_
  )
}

# -----------------------------
# A) Load data + GLOBAL PCA (PC1–PC3)
# -----------------------------
log_message("Loading example data: acacia_pinus")
data(acacia_pinus)

acacia_occ <- acacia_pinus[grep("^Acacia", acacia_pinus$species), ]
stopifnot(all(c("species", "longitude", "latitude") %in% names(acacia_occ)))

log_message("Loading rasters")
bio_files <- list.files(bio_path, pattern = "\\.tif$", full.names = TRUE)
if (length(bio_files) == 0) stop("No BIO .tif files found in bio_path: ", bio_path)
if (!file.exists(elev_path)) stop("Elevation file not found: ", elev_path)

bio_stack <- rast(bio_files)
elev      <- rast(elev_path)
env_stack <- c(bio_stack, elev)
names(env_stack)[nlyr(env_stack)] <- "elevation"

coords <- acacia_occ[, c("longitude", "latitude")]
env_vals <- terra::extract(env_stack, coords)

acacia_env_data <- cbind(acacia_occ["species"], env_vals) %>% na.omit()

# Make scale() return numeric vectors (avoid matrix-columns)
acacia_scaled <- acacia_env_data %>%
  mutate(across(-species, ~ as.numeric(scale(.x))))

env_points_all <- as.matrix(acacia_scaled[, -1])
storage.mode(env_points_all) <- "double"

log_message("Running global PCA (PC1–PC3)")
pca_global <- prcomp(env_points_all, center = TRUE, scale. = FALSE)

pca_scores_all <- as.data.frame(pca_global$x[, 1:3, drop = FALSE])
pca_scores_all$species <- acacia_scaled$species
species_list <- split(pca_scores_all, pca_scores_all$species)

species_names <- sort(names(species_list))
if (!is.null(max_species)) species_names <- head(species_names, max_species)

log_message("Species in PCA list: ", length(species_names))

# -----------------------------
# B) Build HV pools once per species (NO thinning)
# -----------------------------
need_n <- max(baseline_n, max(thin_grid))
log_message("Building HV pools (pool = hv@RandomPoints; need_n=", need_n, ")")

hv_pool <- list()

for (i in seq_along(species_names)) {
  sp <- species_names[i]
  pts3 <- species_list[[sp]][, 1:3, drop = FALSE]
  
  if (nrow(pts3) <= 5) {
    log_message("SKIP HV (too few occurrence points): ", sp, " n=", nrow(pts3))
    next
  }
  
  hv <- tryCatch(
    hypervolume_gaussian(pts3, samples.per.point = samples_per_point, verbose = FALSE),
    error = function(e) NULL
  )
  if (is.null(hv)) {
    log_message("SKIP HV (hypervolume_gaussian failed): ", sp)
    next
  }
  
  pts_pool <- hv@RandomPoints
  if (is.null(pts_pool) || nrow(pts_pool) == 0) {
    log_message("SKIP HV (no RandomPoints): ", sp)
    next
  }
  
  if (is.finite(pool_cap) && nrow(pts_pool) > pool_cap) {
    pts_pool <- pts_pool[sample.int(nrow(pts_pool), pool_cap), , drop = FALSE]
  }
  
  if (nrow(pts_pool) < need_n) {
    log_message("SKIP HV (pool too small): ", sp, " pool=", nrow(pts_pool), " need=", need_n)
    next
  }
  
  hv_pool[[sp]] <- pts_pool
  
  if (i %% 10 == 0) log_message("HV pool progress: ", i, "/", length(species_names))
}

hv_species <- sort(names(hv_pool))
log_message("HV pools built: ", length(hv_species), " species")

# -----------------------------
# C) Baseline diagrams (compute once; save to RDS)
# -----------------------------
log_message("Computing baseline diagrams at n=", baseline_n)

baseline_diagrams <- list()

for (i in seq_along(hv_species)) {
  sp <- hv_species[i]
  pts_all <- hv_pool[[sp]]
  
  pts_base <- cap_sample(pts_all, baseline_n)
  if (is.null(pts_base)) {
    log_message("BASE SKIP (not enough pool points): ", sp)
    next
  }
  
  log_message("BASE PH start: ", sp, " (", i, "/", length(hv_species), ")")
  ph_base <- safe_ph(pts_base, max_dim = max(bn_dims))
  diag_base <- as_diag_df(ph_base)
  
  if (is.null(diag_base)) {
    log_message("BASE SKIP (diagram extraction failed): ", sp)
    next
  }
  
  baseline_diagrams[[sp]] <- diag_base
  log_message("BASE PH done:  ", sp)
}

saveRDS(baseline_diagrams, baseline_rds)
log_message("Saved baseline diagrams to: ", baseline_rds, " | species: ", length(baseline_diagrams))

# Keep only species that have baseline diagrams
hv_species <- intersect(hv_species, names(baseline_diagrams))
log_message("Species with usable baseline diagrams: ", length(hv_species))


# -----------------------------
# D) Run each n_thin separately and SAVE as we go
#    PLUS: write per-species raw CSVs for each n_thin
# -----------------------------

# Folder to hold per-species outputs
out_dir <- "species_results"
dir.create(out_dir, showWarnings = FALSE)

for (n_thin in thin_grid) {
  
  log_message("==================================================")
  log_message("START n_thin = ", n_thin, " | n_rep = ", n_rep)
  log_message("==================================================")
  
  # Master (all-species) raw results for this n_thin
  out_csv <- paste0("bn_results_n", n_thin, "_vs_base", baseline_n, ".csv")
  
  # Folder for per-species raw CSVs at this n_thin
  thin_dir <- file.path(out_dir, paste0("n", n_thin, "_vs_base", baseline_n))
  dir.create(thin_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Create/overwrite master CSV with header so later appends are safe
  write.csv(
    data.frame(species=character(), n_thin=integer(), rep=integer(),
               dimension=integer(), bottleneck=double()),
    file = out_csv, row.names = FALSE
  )
  
  for (i in seq_along(hv_species)) {
    sp <- hv_species[i]
    diag_base <- baseline_diagrams[[sp]]
    pts_all <- hv_pool[[sp]]
    
    if (is.null(pts_all) || nrow(pts_all) < n_thin) {
      log_message("SKIP n_thin (pool too small): ", sp,
                  " pool=", ifelse(is.null(pts_all), NA, nrow(pts_all)))
      next
    }
    
    log_message("Species ", i, "/", length(hv_species), ": ", sp, " | n_thin=", n_thin)
    
    rows_sp <- vector("list", 0)
    k <- 1
    
    for (r in seq_len(n_rep)) {
      pts_rep <- cap_sample(pts_all, n_thin)
      if (is.null(pts_rep)) next
      
      ph_rep <- safe_ph(pts_rep, max_dim = max(bn_dims))
      diag_rep <- as_diag_df(ph_rep)
      if (is.null(diag_rep)) next
      
      for (d in bn_dims) {
        dist <- safe_bottleneck(diag_base, diag_rep, dim = d)
        
        rows_sp[[k]] <- data.frame(
          species    = sp,
          n_thin     = n_thin,
          rep        = r,
          dimension  = d,
          bottleneck = dist
        )
        k <- k + 1
      }
    }
    
    # If we got any results for this species, write them:
    if (length(rows_sp) > 0) {
      bn_sp <- dplyr::bind_rows(rows_sp)
      
      # 1) Append to the master per-n_thin CSV (crash-proof)
      write.table(
        bn_sp, file = out_csv,
        sep = ",", row.names = FALSE,
        col.names = FALSE, append = TRUE
      )
      
      # 2) Write per-species raw CSV for this n_thin
      sp_safe <- gsub("[^A-Za-z0-9_]+", "_", sp)
      sp_file <- file.path(thin_dir, paste0(sp_safe, ".csv"))
      write.csv(bn_sp, sp_file, row.names = FALSE)
      
    } else {
      # Optional: still write an empty per-species file with headers
      # (uncomment if you want every species to have a file)
      # sp_safe <- gsub("[^A-Za-z0-9_]+", "_", sp)
      # sp_file <- file.path(thin_dir, paste0(sp_safe, ".csv"))
      # write.csv(
      #   data.frame(species=character(), n_thin=integer(), rep=integer(),
      #              dimension=integer(), bottleneck=double()),
      #   sp_file, row.names = FALSE
      # )
    }
  }
  
  # ---- Summaries + tests for this n_thin (read from the saved master CSV)
  bn_results_n <- read.csv(out_csv)
  
  overall_summary_n <- bn_results_n %>%
    group_by(n_thin, dimension) %>%
    summarise(
      n_values = sum(is.finite(bottleneck)),
      mean_bn  = mean(bottleneck, na.rm = TRUE),
      sd_bn    = sd(bottleneck, na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    arrange(n_thin, dimension)
  
  species_summary_n <- bn_results_n %>%
    group_by(species, n_thin, dimension) %>%
    summarise(
      n_values = sum(is.finite(bottleneck)),
      mean_bn  = mean(bottleneck, na.rm = TRUE),
      sd_bn    = sd(bottleneck, na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    arrange(n_thin, dimension, desc(mean_bn))
  
  wilcox_vs0_n <- bn_results_n %>%
    filter(is.finite(bottleneck)) %>%
    group_by(n_thin, dimension) %>%
    summarise(
      p_value = tryCatch(
        wilcox.test(bottleneck, mu = 0, alternative = "greater")$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )
  
  overall_file  <- paste0("overall_summary_n", n_thin, "_vs_base", baseline_n, ".csv")
  species_file  <- paste0("species_summary_n", n_thin, "_vs_base", baseline_n, ".csv")
  wilcox_file   <- paste0("wilcox_vs0_n", n_thin, "_vs_base", baseline_n, ".csv")
  
  write.csv(overall_summary_n, overall_file, row.names = FALSE)
  write.csv(species_summary_n, species_file, row.names = FALSE)
  write.csv(wilcox_vs0_n,     wilcox_file, row.names = FALSE)
  
  # Also copy summaries into the per-n_thin folder for convenience
  file.copy(overall_file, file.path(thin_dir, "overall_summary.csv"), overwrite = TRUE)
  file.copy(species_file, file.path(thin_dir, "species_summary.csv"), overwrite = TRUE)
  file.copy(wilcox_file,  file.path(thin_dir, "wilcox_vs0.csv"), overwrite = TRUE)
  
  log_message("DONE n_thin=", n_thin,
              " | wrote: ", out_csv,
              " | per-species folder: ", thin_dir,
              " | plus summaries/tests CSVs")
}

log_message("ALL DONE")
