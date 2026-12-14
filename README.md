# castSDM <img src="man/figures/logo.svg" align="right" height="145" alt="castSDM logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml)
[![Version](https://img.shields.io/badge/version-0.82.0-0F4D92.svg)](DESCRIPTION)
[![R >= 4.1.0](https://img.shields.io/badge/R-%E2%89%A5%204.1.0-2A9D8F.svg)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-334155.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Site-Level Counterfactual Climate Attribution and Multi-Model Consensus Reliability for Species Distribution Models.**

`castSDM` preserves a leak-free, standard species distribution modeling (SDM) backbone across five built-in engines (`GAM`, `MaxEnt`, `Random Forest`, `GLM`, and `GBM`) while attaching two intuitive downstream modules (`cast_explain()`, `cast_explain_raster()`): **site-level counterfactual climate attribution via G-computation** (holding local non-climate terrain, hydrology, soil, and land-cover covariates fixed in place) and **training-only 4-peer consensus uncertainty zoning** (`20` spatial-block-stratified GAM resamples combined with cross-engine voting across `MaxEnt`, `RF`, `GLM`, and `GBM`).

---

## Why castSDM?

High holdout AUC on contemporary occurrence data shows that a model discriminates suitable from unsuitable habitat, but standard workflows leave three practical gaps during climate-change interpretation:

- **Tree ensembles (`RF` / `GBM`) and global `PDP` fail site-level climate attribution**: Despite achieving `0.984–0.985` spatial holdout AUC across `300` real species, step-function `Random Forest` (`ρ = 0.256` virtual, `0.360` real) and `GBM` (`ρ = 0.330` virtual, `0.342` real) fragment counterfactual response gradients, while global Partial Dependence Plots (`PDP`) average out local non-climate context (`p = 2.0e-22` higher MAE across `293` climate-active species).
- **Local linear slopes (`s(1 - s)`) struggle across nonlinear thresholds**: First-order derivatives miss probability saturation and unimodal response turnarounds under multi-driver future shifts (`virtual ρ = 0.632` vs. `castSDM 0.747`; higher real-species MAE, `p = 0.013`).
- **Extrapolation surfaces (`MESS` / `AOA`) and `biomod2` ensemble SD miss directional flips**: Across both `20` virtual species and `300` real species, distance-based applicability masks (`MESS > 0`, Meyer–Pebesma `AOA`) and ensemble spread (`biomod2 EnsSD`) show near-random early warning for response-sign reversals (`virtual ROC-AUC 0.445–0.564`; `real 0.534–0.579`), whereas `castSDM` 4-peer consensus identifies reversal-prone regions (`virtual ROC-AUC 0.849–0.890`; `real 0.670–0.769`).

`castSDM` addresses all three gaps at the downstream explanation layer without disrupting standard SDM variable screening, spatial cross-validation, or multi-scenario mapping.

---

## Verified Empirical Highlights

Across **20 virtual China species** (known noise-free `2085 SSP5-8.5` ground-truth shifts), **300 stratified real China species** spanning 7 taxonomic classes (`Fish`, `Amphibia`, `Mammalia`, `Reptilia`, `Aves`, `Insecta`, `Tracheophyta`; `294` climate-active), and **2 end-to-end case studies**:

| Diagnostic Criterion | `castSDM` | Baseline / Toolkit Comparator | Key Outcome |
| :--- | :---: | :---: | :--- |
| Virtual ground-truth attribution (joint / single, `n = 20`) | **ρ = 0.747 / 0.790** | `PDP`: `0.720 / 0.653` \| `Slope`: `0.632 / 0.720` \| `RF`: `0.256 / 0.278` \| `GBM`: `0.330 / 0.390` | Recovers site-level nonlinear shifts across local backgrounds |
| Real-species climate attribution MAE (`293` spp., joint vs. 5-engine B) | **MAE = 0.0146** | `PDP`: `0.0164` (`p = 2.0e-22`) \| `RF`: `0.0198` (`p = 5.8e-23`) \| `GBM`: `0.0210` (`p = 3.8e-30`) | Beats `PDP` (`73.7%` win), `RF` (`79.2%`), `GBM` (`83.6%`), `GLM` (`61.8%`) |
| 4-Peer consensus reliability mask (virtual joint, `n = 20`) | **96.2%** acc (`54.5%` area) | `2-Peer >=80%`: `91.3%` (`47.6%`) \| `EnsSD Low50`: `82.8%` \| `MESS`: `79.9%` \| `AOA`: `77.8%` | Flagged `<70%` drops to `56.8%` acc (`34.3%` severe reversals) |
| Error early-warning ROC-AUC (`virtual / 291 real spp.`) | **0.849–0.890 / 0.670–0.769** | `biomod2 EnsSD`: `0.564 / 0.534` \| `MESS`: `0.459 / 0.579` \| `AOA`: `0.445 / 0.572` | Outperforms `MESS`, `AOA`, and ensemble SD; `4-Peer` `+15.3 pp` over `2-Peer` in `[0.8,0.9)` bin |
| Spatial holdout (`300` real species, `100%` convergence) | **AUC 0.984**, **Brier 0.0260** | `MaxEnt`: `AUC 0.986, Brier 0.0315` \| `RF`: `0.985, 0.0255` \| `GLM`: `0.983, 0.0259` \| `GBM`: `0.984, 0.0265` | Matches top discrimination with substantially lower Brier error than MaxEnt |
| Single-core desktop case runs (*E. amurensis*, *S. pylzovi*) | **61.9 s** / **43.7 s** | Multi-stage manual scripting | Full 5-engine fit, multi-SSP mapping, 4-peer attribution & GeoTIFF zoning |

---

## Four-Stage Architecture & Core Functions

| Workflow Stage | Responsibility | Core Functions | Key Outputs |
| :--- | :--- | :--- | :--- |
| **Stage 1. Data & Raster Preparation** | Standardize occurrences, spatial thinning, adaptive background sampling, and study-area grids | `cast_prepare()`, `cast_thin()`, `cast_background()`, `cast_study_area()` | Clean presence/background frames and aligned environmental rasters |
| **Stage 2. Standard SDM & Projection** | Training-only collinearity (`|r| <= 0.7`, `VIF <= 5`) + BIC screening, 5-engine fitting (`GAM`, `MaxEnt`, `RF`, `GLM`, `GBM`), spatial CV, and scenario mapping | `cast_select()`, `cast_fit()`, `cast_cv()`, `cast_evaluate()`, `cast_predict()` | Screened predictors, AUC/TSS/Brier metrics, current & multi-scenario suitability, range gain/loss |
| **Stage 3. Climate Attribution & Consensus** | Site-level G-computation intervening on target drivers while holding non-climate habitat fixed; `20` spatial-block refits + 4-peer voting (`MaxEnt`, `RF`, `GLM`, `GBM`) | `cast_explain()`, `cast_explain_raster()` | Single- and joint-driver counterfactual shifts (`delta_p`, `delta_link`), resample/engine agreement, consensus grade |
| **Stage 4. Standardized Maps & Export** | Block-streaming raster writes (`FLT4S` GeoTIFF) and unified ecological maps with optional basemap insets | `cast_explain_raster()`, `plot()`, `cast_figures()`, `summary()` | Environmental change, counterfactual shift, continuous consensus, and 3-tier reliability zones |

---

## Installation

Install the development version directly from GitHub:

```r
# install.packages("remotes")
remotes::install_github("EldonQ/castSDM")
```

To enable all five modeling engines (`GAM`, `MaxEnt`, `Random Forest`, `GLM`, `GBM`) and raster/cartographic plotting:

```r
install.packages(c("mgcv", "maxnet", "ranger", "gbm", "terra", "sf", "ggplot2", "patchwork", "pROC"))
```

---

## Quick Start

```r
library(castSDM)
library(terra)

# Load bundled real-data example (Schizopygopsis pylzovi)
ext_dir   <- system.file("extdata/schizopygopsis_pylzovi", package = "castSDM")
ex        <- readRDS(file.path(ext_dir, "records.rds"))
train_df  <- ex$data[ex$partition == "train", c("lon", "lat", "presence", ex$variables)]
test_df   <- ex$data[ex$partition == "holdout", c("lon", "lat", "presence", ex$variables)]
fold_tr   <- ex$fold[ex$partition == "train"]
current_r <- rast(file.path(ext_dir, "current.tif"))
future_r  <- rast(file.path(ext_dir, "future.tif"))

# 1. Stage 2: Leak-free screening, 5-engine fitting & spatial evaluation
sel <- cast_select(train_df, response = "presence", method = "collinear_bic",
                   env_vars = ex$variables)
fit <- cast_fit(train_df, screen = sel,
                models = c("gam", "maxent", "rf", "glm", "gbm"),
                gam_backend = ex$fit_settings$gam_backend, seed = 42)
ev  <- cast_evaluate(fit, test_df, threshold_method = "max_tss")

# 2. Stage 3: Site-level G-computation attribution & 4-peer consensus reliability
clim_vars <- intersect(ex$climate_vars, fit$env_vars)
ex_pt <- cast_explain(
  fit,
  newdata = test_df[1:120, ],
  future_data = ex$future[ex$partition == "holdout", ][1:120, ],
  vars = clim_vars,
  data = train_df,
  model = "gam",
  peer_models = c("maxent", "rf", "glm", "gbm"),
  folds = fold_tr,
  mode = "both",
  n_boot = 20L,
  threshold = 0.80
)
summary(ex_pt)
plot(ex_pt, type = "distribution")

# 3. Stage 4: Stream 5-layer attribution & consensus reliability GeoTIFF across rasters
r_ex <- cast_explain_raster(
  fit,
  current_raster = current_r[[fit$env_vars]],
  future_raster = future_r[[clim_vars]],
  vars = clim_vars,
  data = train_df,
  model = "gam",
  peer_models = c("maxent", "rf", "glm", "gbm"),
  folds = fold_tr,
  n_boot = 20L,
  threshold = 0.80,
  filename = tempfile(fileext = ".tif")
)
plot(r_ex, type = "triptych")
```

For end-to-end automated spatial CV protocols and standardized figure exports, see `cast_run()`, `cast_protocol()`, `cast_figures()`, and the interactive explorer `cast_app()`.

---

## Documentation

- **Package Vignette**: Run `vignette("castSDM", package = "castSDM")` or read [vignettes/castSDM.Rmd](vignettes/castSDM.Rmd).
- **Function Reference**: Run `?cast_explain` and `?cast_explain_raster` after installation.
- **Release Notes**: See [NEWS.md](NEWS.md).

## Citation

If you use `castSDM` in your research, please cite:

> Q, L. (2026). *castSDM: Counterfactual Explanation and Spatial Reliability for Species Distribution Models*. R package version 0.82.0. https://github.com/EldonQ/castSDM

## License

GPL (>= 3). See [DESCRIPTION](DESCRIPTION).
