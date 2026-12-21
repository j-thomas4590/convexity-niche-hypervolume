# ==============================================================
# Hypervolume bandwidth sensitivity (baseline_n fixed, bandwidth multiplier test)
# Crash-proof version: runs each bw_mult separately and saves outputs
# ==============================================================
# Baseline per species:
#   - Estimate bandwidth bw1 = estimate_bandwidth(pts3)  [default method]
#   - Fit HV with kde.bandwidth = bw1
#   - Sample baseline_n points from hv@RandomPoints -> PH -> baseline diagram
#
# For each bw_mult (e.g. 0.5, 1.5):
#   - Re-estimate bw1 again (same method; deterministic)
#   - Fit HV with kde.bandwidth = bw1 * bw_mult (fallback numeric scaling)
#   - Repeat n_rep times:
#       sample baseline_n points -> PH -> bottleneck vs baseline diagram
#   - Save master raw CSV + per-species raw CSVs + summaries/tests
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

log_file <- "hv_bw_run_log.txt"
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
n_rep      <- 10

samples_per_point <- 50
bn_dims <- c(1, 2)

max_species <- NULL

# Bandwidth multipliers to test (baseline is implicitly bw_mult = 1.0)
bw_multipliers <- c(0.5, 1.5)

# Optional cap on hv@RandomPoints (if pools are huge)
pool_cap <- Inf  # e.g. 50000; Inf = no cap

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

# Outputs
baseline_rds <- paste0("baseline_diagrams_bw1_n", baseline_n, ".rds")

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
  D1 <- diag_base[diag_base$dimension == dim, c("dimension","birth","death"), drop = FALSE]
  D2 <- diag_rep [diag_rep $dimension == dim, c("dimension","birth","death"), drop = FALSE]
  if (nrow(D1) == 0 || nrow(D2) == 0) return(NA_real_)
  tryCatch(
    TDA::bottleneck(Diag1 = as.matrix(D1), Diag2 = as.matrix(D2), dimension = dim),
    error = function(e) NA_real_
  )
}

fmt_mult   <- function(x) gsub("\\.", "p", format(x, trim = TRUE))
safe_token <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)

# -----------------------------
# A) Load data + GLOBAL PCA (PC1–PC3)
# -----------------------------
log_message("Loading example data: acacia_pinus")
data(acacia_pinus)

acacia_occ <- acacia_pinus[grep("^Acacia", acacia_pinus$species), ]
stopifnot(all(c("species","longitude","latitude") %in% names(acacia_occ)))

log_message("Loading rasters")
bio_files <- list.files(bio_path, pattern = "\\.tif$", full.names = TRUE)
if (length(bio_files) == 0) stop("No BIO .tif files found in bio_path: ", bio_path)
if (!file.exists(elev_path)) stop("Elevation file not found: ", elev_path)

bio_stack <- rast(bio_files)
elev      <- rast(elev_path)
env_stack <- c(bio_stack, elev)
names(env_stack)[nlyr(env_stack)] <- "elevation"

coords   <- acacia_occ[, c("longitude","latitude")]
env_vals <- terra::extract(env_stack, coords)

acacia_env_data <- cbind(acacia_occ["species"], env_vals) %>% na.omit()

# Ensure scale() returns numeric vectors (avoid matrix-columns)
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
# B) Baseline diagrams (bw_mult = 1.0)
# -----------------------------
log_message("Computing baseline diagrams (bw x1.0, n=", baseline_n, ")")

baseline_diagrams <- list()

ct <- list(too_few=0, bw_fail=0, hv_fail=0, pool_small=0, ph_fail=0, diag_fail=0, ok=0)

for (i in seq_along(species_names)) {
  sp <- species_names[i]
  pts3 <- as.matrix(species_list[[sp]][, 1:3, drop = FALSE])
  storage.mode(pts3) <- "double"
  
  if (nrow(pts3) <= 5) {
    ct$too_few <- ct$too_few + 1
    next
  }
  
  bw1 <- tryCatch(hypervolume::estimate_bandwidth(pts3), error = function(e) {
    ct$bw_fail <- ct$bw_fail + 1
    log_message("BASE BW ERROR ", sp, " | ", conditionMessage(e))
    NULL
  })
  if (is.null(bw1)) next
  
  hv1 <- tryCatch(
    hypervolume::hypervolume_gaussian(
      data = pts3,
      samples.per.point = samples_per_point,
      kde.bandwidth = bw1,  # pass estimate_bandwidth object directly
      verbose = FALSE
    ),
    error = function(e) {
      ct$hv_fail <- ct$hv_fail + 1
      log_message("BASE HV ERROR ", sp, " | ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(hv1)) next
  
  pool <- hv1@RandomPoints
  if (is.null(pool) || nrow(pool) < baseline_n) {
    ct$pool_small <- ct$pool_small + 1
    next
  }
  if (is.finite(pool_cap) && nrow(pool) > pool_cap) {
    pool <- pool[sample.int(nrow(pool), pool_cap), , drop = FALSE]
  }
  
  ph_base <- safe_ph(cap_sample(pool, baseline_n), max_dim = max(bn_dims))
  if (is.null(ph_base)) {
    ct$ph_fail <- ct$ph_fail + 1
    next
  }
  
  diag_base <- as_diag_df(ph_base)
  if (is.null(diag_base)) {
    ct$diag_fail <- ct$diag_fail + 1
    next
  }
  
  baseline_diagrams[[sp]] <- diag_base
  ct$ok <- ct$ok + 1
  
  if (i %% 10 == 0) log_message("Baseline progress: ", i, "/", length(species_names), " | ok=", ct$ok)
}

log_message("Baseline counts: ok=", ct$ok,
            " | too_few=", ct$too_few,
            " | bw_fail=", ct$bw_fail,
            " | hv_fail=", ct$hv_fail,
            " | pool_small=", ct$pool_small,
            " | ph_fail=", ct$ph_fail,
            " | diag_fail=", ct$diag_fail)

saveRDS(baseline_diagrams, baseline_rds)
log_message("Saved baseline diagrams: ", baseline_rds, " | species: ", length(baseline_diagrams))

usable_species <- sort(names(baseline_diagrams))
log_message("Species with usable baseline: ", length(usable_species))
if (length(usable_species) == 0) stop("No baseline diagrams produced. Check hv_bw_run_log.txt.")

# -----------------------------
# C) Run each bw_mult separately and SAVE as we go
# -----------------------------
out_dir <- "bandwidth_results"
dir.create(out_dir, showWarnings = FALSE)

for (bw_mult in bw_multipliers) {
  
  bw_tag <- fmt_mult(bw_mult)
  
  log_message("==================================================")
  log_message("START bw_mult = ", bw_mult, " (tag=", bw_tag, ") | n_rep=", n_rep)
  log_message("==================================================")
  
  out_csv <- paste0("bn_results_bw", bw_tag, "_n", baseline_n, "_vs_bw1.csv")
  bw_dir  <- file.path(out_dir, paste0("bw", bw_tag, "_vs_bw1_n", baseline_n))
  dir.create(bw_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Master CSV header
  write.csv(
    data.frame(species=character(), bw_mult=double(), n=integer(), rep=integer(),
               dimension=integer(), bottleneck=double()),
    file = out_csv, row.names = FALSE
  )
  
  for (i in seq_along(usable_species)) {
    sp <- usable_species[i]
    pts3 <- as.matrix(species_list[[sp]][, 1:3, drop = FALSE])
    storage.mode(pts3) <- "double"
    
    diag_base <- baseline_diagrams[[sp]]
    
    # Re-estimate bandwidth each time (same method as baseline)
    bw1 <- tryCatch(hypervolume::estimate_bandwidth(pts3), error = function(e) {
      log_message("ALT BW ERROR ", sp, " | ", conditionMessage(e))
      NULL
    })
    if (is.null(bw1)) next
    
    # Scale it: try scaling the estimate object; fallback to numeric scaling
    bw_alt <- tryCatch(bw1 * bw_mult, error = function(e) NULL)
    if (is.null(bw_alt)) bw_alt <- as.numeric(bw1) * bw_mult
    
    log_message("Species ", i, "/", length(usable_species), ": ", sp,
                " | bw_mult=", bw_mult,
                " | bw_alt_num=", paste(signif(as.numeric(bw_alt), 4), collapse = ","))
    
    hv_alt <- tryCatch(
      hypervolume::hypervolume_gaussian(
        data = pts3,
        samples.per.point = samples_per_point,
        kde.bandwidth = bw_alt,
        verbose = FALSE
      ),
      error = function(e) {
        log_message("HV ERROR ", sp, " | bw_mult=", bw_mult, " | ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(hv_alt)) next
    
    pool <- hv_alt@RandomPoints
    if (is.null(pool) || nrow(pool) < baseline_n) {
      log_message("SKIP bw_mult (pool too small): ", sp,
                  " | pool=", ifelse(is.null(pool), NA, nrow(pool)))
      next
    }
    if (is.finite(pool_cap) && nrow(pool) > pool_cap) {
      pool <- pool[sample.int(nrow(pool), pool_cap), , drop = FALSE]
    }
    
    rows_sp <- list(); k <- 1
    
    for (r in seq_len(n_rep)) {
      pts_rep <- cap_sample(pool, baseline_n)
      if (is.null(pts_rep)) next
      
      ph_rep <- safe_ph(pts_rep, max_dim = max(bn_dims))
      diag_rep <- as_diag_df(ph_rep)
      if (is.null(diag_rep)) next
      
      for (d in bn_dims) {
        rows_sp[[k]] <- data.frame(
          species    = sp,
          bw_mult    = bw_mult,
          n          = baseline_n,
          rep        = r,
          dimension  = d,
          bottleneck = safe_bottleneck(diag_base, diag_rep, dim = d)
        )
        k <- k + 1
      }
    }
    
    if (length(rows_sp) > 0) {
      bn_sp <- dplyr::bind_rows(rows_sp)
      
      # Append to master (crash-proof)
      write.table(
        bn_sp, file = out_csv,
        sep = ",", row.names = FALSE,
        col.names = FALSE, append = TRUE
      )
      
      # Per-species raw CSV
      sp_file <- file.path(bw_dir, paste0(safe_token(sp), ".csv"))
      write.csv(bn_sp, sp_file, row.names = FALSE)
    }
  }
  
  # ---- Summaries + tests for this bw_mult
  bn_results_m <- read.csv(out_csv)
  
  overall_summary_m <- bn_results_m %>%
    group_by(bw_mult, dimension) %>%
    summarise(
      n_values = sum(is.finite(bottleneck)),
      mean_bn  = mean(bottleneck, na.rm = TRUE),
      sd_bn    = sd(bottleneck, na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    arrange(bw_mult, dimension)
  
  species_summary_m <- bn_results_m %>%
    group_by(species, bw_mult, dimension) %>%
    summarise(
      n_values = sum(is.finite(bottleneck)),
      mean_bn  = mean(bottleneck, na.rm = TRUE),
      sd_bn    = sd(bottleneck, na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    arrange(bw_mult, dimension, desc(mean_bn))
  
  wilcox_vs0_m <- bn_results_m %>%
    filter(is.finite(bottleneck)) %>%
    group_by(bw_mult, dimension) %>%
    summarise(
      p_value = tryCatch(
        wilcox.test(bottleneck, mu = 0, alternative = "greater")$p.value,
        error = function(e) NA_real_
      ),
      .groups  = "drop"
    )
  
  overall_file <- paste0("overall_summary_bw", bw_tag, "_n", baseline_n, "_vs_bw1.csv")
  species_file <- paste0("species_summary_bw", bw_tag, "_n", baseline_n, "_vs_bw1.csv")
  wilcox_file  <- paste0("wilcox_vs0_bw", bw_tag, "_n", baseline_n, "_vs_bw1.csv")
  
  write.csv(overall_summary_m, overall_file, row.names = FALSE)
  write.csv(species_summary_m, species_file, row.names = FALSE)
  write.csv(wilcox_vs0_m,     wilcox_file,  row.names = FALSE)
  
  # Copy summaries into per-mult folder
  file.copy(overall_file, file.path(bw_dir, "overall_summary.csv"), overwrite = TRUE)
  file.copy(species_file, file.path(bw_dir, "species_summary.csv"), overwrite = TRUE)
  file.copy(wilcox_file,  file.path(bw_dir, "wilcox_vs0.csv"), overwrite = TRUE)
  
  log_message("DONE bw_mult=", bw_mult,
              " | wrote: ", out_csv,
              " | per-species folder: ", bw_dir)
}

log_message("ALL DONE")
