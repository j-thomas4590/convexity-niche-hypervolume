# convexity-niche-hypervolume

# Convexity is the exception, not the rule, in realized ecological niches

## 1. Overview

This repository contains all R scripts and code needed to reproduce the analyses for *“Niche hypervolumes are not necessarily convex”*.

It includes:

* Analyses of **Acacia species occurrences** using PCA, hypervolumes, and TDA.
* Synthetic 2D datasets comparing hypervolume estimation methods (Gaussian KDE, SVM, TPD, MASS KDE).
* Persistent homology (PH) and bottleneck distance computations.
* Publication-quality plots of species niches and TDA results.

---

## 2. Dependencies

All scripts require **R ≥ 4.2** and the following packages:

```r
# Data manipulation
install.packages(c("dplyr", "tidyr", "purrr", "reshape2"))

# Spatial / raster
install.packages(c("raster", "terra"))

# Hypervolume & KDE
install.packages("hypervolume")
install.packages("MASS")
install.packages("e1071")  # for SVM

# TDA
install.packages("TDA")
install.packages("TDAstats")

# Visualization
install.packages(c("ggplot2", "cowplot", "patchwork", "viridis", "geometry"))

# Trait probability densities
install.packages("TPD")  # if not available on CRAN, use devtools::install_github()
```

---

## 3. Acacia occurrence data

* Species occurrence data is provided by the `acacia_pinus` dataset in the `hypervolume` package.
* Environmental layers are downloaded from **WorldClim v2.1** (2.5 arc-minutes): [WorldClim v2.1](https://www.worldclim.org/data/worldclim21.html)

**Required layers:**

* BIO1–BIO19 (temperature & precipitation) in `.tif` format
* Elevation (`wc2.1_2.5m_elev.tif`)

Run the scripts from the repository root. Place the bioclimatic `.tif` files
in `data/worldclim/bio/` and the elevation raster at
`data/worldclim/elev/elevation.tif`. Alternatively, the scripts check the
nested bioclimatic directory `data/worldclim/bio_2.5m/climate/wc2.1_2.5m/`
reported during review and search under `data/worldclim/` for one elevation
file named `elevation.tif` or `wc2.1_2.5m_elev.tif`. If the elevation file
cannot be found uniquely, place it at the original path above.


## 4. Script descriptions

### 4.1 `Tda_convex_test_Acacia.R` 

* **Purpose:** Computes global PCA on Acacia occurrence points, builds **hypervolumes per species**, and performs **persistent homology** to test for convexity.
* **Outputs:**

  * `tda_combined`: dataframe with TDA convexity classification per species
  * Summary bar plot comparing convex vs non-convex species
  * `acacia_plot_objects.rds`, containing `pca_scores_list`, `hv_list`, `PH_list_occ`, and `PH_list_hv` for downstream plotting

### 4.2 `Acacia_full_plots.R` 

* **Purpose:** Batch plotting of **occurrence points**, **hypervolumes**, and **persistent homology diagrams** for all Acacia species.
* **Key functions:**

  * `make_scatter_plot()`: plots PCA scores or hypervolume points
  * `make_PH_plot()`: plots persistent homology (birth–death) diagrams
  * `make_page()`: combines species plots into pages for visualization
* **Input:** Run `Tda_convex_test_Acacia.R` first; this script reads `acacia_plot_objects.rds`.
* **Outputs:** PNG pages in `pages/` folder.

### 4.3 `Comparing_hypervolumes_synthetic_data.R` 

* **Purpose:** Creates **synthetic 2D datasets** of two circular blobs at varying distances.
* **Generates hypervolume estimates** using:

  * Gaussian KDE (`hypervolume_gaussian`)
  * Half-bandwidth Gaussian KDE
  * SVM-based hypervolume (`hypervolume_svm`)
  * MASS KDE (`kde2d`)
  * TPD
* **Outputs:** `all_points_df` in the R session and `synthetic_all_points.rds`, containing the `all_points` list for the next script.

### 4.4 `Tda_touching_synthetic_data.R`

* **Purpose:** Runs **TDA (persistent homology)** on the synthetic datasets produced by `Comparing_hypervolumes_synthetic_data.R`.
* **Input:** Run `Comparing_hypervolumes_synthetic_data.R` first; this script reads `synthetic_all_points.rds`.
* **Tasks:**

  * Thins points for plotting (≤200 points)
  * Computes PH (H0 + H1)
  * Generates scatter + PH plots in a grid for each method
* **Outputs:** Final combined grid showing raw points, hypervolume points, and PH diagrams.

### 4.5 `bottleneck_synthetic.R` 

* **Purpose:** Computes **bottleneck distances** between raw PH and PH from different hypervolume methods for synthetic datasets.
* **Input:** Run `Tda_touching_synthetic_data.R` first in the same R session; it creates the `all_PH` object used here.
* **Outputs:** `bottleneck_results` dataframe with distances per method and dimension (H0 and H1).

### 4.6 `Bottlenecks_Acacia_Thinning.R` 

* **Purpose:** Computes **bottleneck distances** between base simulation for 72 Acacia species and different data thinning settings (100,200,400).
* **Outputs:** CSV files containing mean and standard deviation of bottleneck distances.


### 4.7 `Bottlenecks_Acacia_Band.R` 

* **Purpose:** Computes **bottleneck distances** between base simulations for 72 Acacia species and different data bandwidth settings (100,200,400).
* **Outputs:** CSV files containing mean and standard deviation of bottleneck distances.





