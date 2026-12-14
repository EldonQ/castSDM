# castSDM <img src="man/figures/logo.svg" align="right" height="145" alt="castSDM logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml)
[![Version](https://img.shields.io/badge/version-0.84.0-0F4D92.svg)](DESCRIPTION)
[![R >= 4.1.0](https://img.shields.io/badge/R-%E2%89%A5%204.1.0-2A9D8F.svg)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-334155.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Site-Level Counterfactual Climate Attribution and Multi-Model Consensus Reliability for Species Distribution Models.**

`castSDM` preserves a leak-free, standard species distribution modeling (SDM) backbone across five built-in engines (`GAM`, `MaxEnt`, `Random Forest`, `GLM`, and `GBM`) while attaching two intuitive downstream modules (`cast_explain()`, `cast_explain_raster()`): **site-level climate effect attribution via a continuous smooth ensemble (`model = "smooth"`, equal-weight `GAM + MaxEnt + GLM`)** (holding local non-climate terrain, hydrology, soil, and land-cover covariates unchanged) and **trend-confidence zoning with substantive-change screening** (`0.70 ×` `20` spatial-block-stratified resamples `+ 0.30 ×` smooth-model agreement, masking trivial background shifts `|Δp| < min_change` with default `min_change = 0.01` as `"No major change"`).

---

## Why castSDM?

High holdout AUC on contemporary occurrence data shows that a model discriminates suitable from unsuitable habitat, but standard workflows leave three practical gaps during climate-change interpretation:

- **Tree ensembles (`RF` / `GBM`) and global `PDP` fail site-level climate attribution**: Despite achieving `0.984–0.985` spatial holdout AUC across `300` real species, step-function `Random Forest` (`ρ = 0.324` virtual, `0.360` real) and `GBM` (`ρ = 0.420` virtual, `0.342` real) fragment climate-response gradients, while global Partial Dependence Plots (`PDP`) average out local non-climate context (`p = 3.6e-26` higher joint MAE across `293` climate-active species). `castSDM`'s continuous smooth ensemble (`GAM + MaxEnt + GLM`) ranks **#1 overall** on real-species joint attribution (`ρ = 0.715`, beating `biomod2 All-5` `0.682`, `p = 0.0094`).
- **Local linear slopes (`s(1 - s)`) struggle across nonlinear thresholds**: First-order derivatives miss probability saturation and unimodal response turnarounds under multi-driver future shifts (`virtual joint ρ = 0.727` vs. `castSDM 0.779`, sign accuracy `90.1%` vs. `91.9%`; real joint `ρ = 0.611` vs. `0.715`, `p = 8.7e-17`).
- **Extrapolation surfaces (`MESS` / `AOA`), `biomod2` ensemble SD, and tree-polluted consensus miss directional flips**: Across both `30` realistic virtual species and `293` real species, distance-based applicability masks (`MESS > 0`, Meyer–Pebesma `AOA`) and ensemble spread (`biomod2 EnsSD`) show weak early warning for response-sign reversals (`virtual ROC-AUC 0.462–0.584`; `real joint 0.566–0.595`). Removing noisy tree models (`RF`/`GBM`) from consensus voting and combining `0.70` spatial-block resampling with `0.30` smooth-model agreement yields **`93.1%–94.3%`** directional accuracy across **`83.8%–84.9%`** coverage, ranks **#1 in virtual reversal early warning (`0.844`)**, and outperforms all external baselines on real species (`0.669`). Default `min_change = 0.01` keeps negligible non-habitat background fluctuations out of directional gain/loss zones.

`castSDM` addresses all three gaps at the downstream explanation layer without disrupting standard SDM variable screening, spatial cross-validation, or multi-scenario mapping.

---

## Verified Empirical Highlights

Across **30 realistic virtual China species** (`Skewed_Threshold`, `Clim_x_Clim`, `Clim_x_Hab`; half spatially biased), **300 stratified real China species** spanning 7 taxonomic classes (`293` climate-active), and **2 end-to-end case studies**:

| Diagnostic Criterion | `castSDM` | Baseline / Toolkit Comparator | Key Outcome |
| :--- | :---: | :---: | :--- |
| Real-species climate attribution (`293` spp., joint / single vs. 5-engine B) | **ρ = 0.715 / 0.834** (#1 overall) | `biomod2 All-5`: `0.682 / 0.799` \| `MaxEnt`: `0.675 / 0.820` \| `GAM`: `0.624` \| `Slope`: `0.611` \| `PDP`: `0.597` \| `RF`: `0.360` \| `GBM`: `0.342` | #1 joint (`p = 0.0094` vs. `biomod2`, `p = 5.0e-21` vs. `PDP`, `p = 1.3e-37` vs. `RF`) and #1 single (`ρ = 0.834`) |
| Realistic virtual attribution (joint / single, `n = 30`) | **MAE 0.0430** (#1), **RMSE 0.0591** (#1), **Sign 91.9%** (#1), **single ρ 0.802** (#1) | `biomod2 All-5`: `MAE 0.0474, Sign 87.0%` \| `PDP`: `0.0532, 88.9%` \| `Slope`: `0.0486, 90.1%` \| `RF`: `0.0820, 61.2%` | Lowest joint error & highest sign accuracy across thresholds and interactions |
| Trend-confidence screening (`>= 80%`, virtual / real) | **94.3%** acc (`83.8%` area) / **93.1%** agree (`84.9%` area) | `GAM 95% CI`: `97.4%` (`63.2%`) / `93.6%` (`43.6%`) \| `MESS`: `90.3%` / `90.2%` \| `AOA`: `90.5%` / `90.5%` \| `EnsSD Low50`: `84.7%` / `91.5%` | High agreement with broad coverage; flagged `<70%` isolates reversal hotspots (`60.5%` virtual / `50.7%` real) |
| Error early-warning ROC-AUC (virtual / 293 real joint) | **0.844** (#1) / **0.669** (single virtual **0.859**) | `GAM 95% CI`: `0.806 / 0.659` \| `Tree 4-Peer`: `0.785 / 0.647` \| `EnsSD`: `0.584 / 0.595` \| `MESS`: `0.462 / 0.585` \| `AOA`: `0.509 / 0.566` | #1 on virtual reversals and outperforms all external baselines on real species |
| Spatial holdout (`300` real species, `100%` convergence) | **GAM AUC 0.984**, **Brier 0.0260** | `MaxEnt`: `AUC 0.986, Brier 0.0315` \| `RF`: `0.985, 0.0255` \| `GLM`: `0.983, 0.0259` \| `GBM`: `0.984, 0.0265` | Matches top discrimination with substantially lower Brier error than MaxEnt |
| Single-core desktop case runs (*E. amurensis*, *S. pylzovi*) | **44.3 s** / **30.8 s** | `60.6%` / `15.6%` confident substantive change area (`38.0%` / `82.2%` flat non-habitat masked as `No major change`) | Separates meaningful climate trends cleanly from background stability |

---

## Four-Stage Architecture & Core Functions

| Workflow Stage | Responsibility | Core Functions | Key Outputs |
| :--- | :--- | :--- | :--- |
| **Stage 1. Data & Raster Preparation** | Standardize occurrences, spatial thinning, adaptive background sampling, and study-area grids | `cast_prepare()`, `cast_thin()`, `cast_background()`, `cast_study_area()` | Clean presence/background frames and aligned environmental rasters |
| **Stage 2. Standard SDM & Projection** | Training-only collinearity (`|r| <= 0.7`, `VIF <= 5`) + BIC screening, 5-engine fitting (`GAM`, `MaxEnt`, `RF`, `GLM`, `GBM`), spatial CV, and scenario mapping | `cast_select()`, `cast_fit()`, `cast_cv()`, `cast_evaluate()`, `cast_predict()` | Screened predictors, AUC/TSS/Brier metrics, current & multi-scenario suitability, range gain/loss |
| **Stage 3. Climate Attribution & Consensus** | Smooth counterfactual G-computation (`GAM + MaxEnt + GLM`) holding non-climate habitat fixed; `0.70 ×` `20` spatial-block resamples `+ 0.30 ×` smooth-peer voting | `cast_explain()`, `cast_explain_raster()` | Single- and joint-driver counterfactual shifts (`delta_p`, `delta_link`), resample/engine agreement, consensus grade |
| **Stage 4. Standardized Maps & Export** | Block-streaming raster writes (`FLT4S` GeoTIFF) and unified ecological maps with negligible-change masking (`min_change = 0.01`) | `cast_explain_raster()`, `plot()`, `cast_figures()`, `summary()` | Environmental change, suitability shift, trend confidence, and 4-category maps (`Confident gain`, `Confident loss`, `Uncertain`, `No major change`) |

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

# 2. Stage 3: Smooth counterfactual attribution & consensus reliability
clim_vars <- intersect(ex$climate_vars, fit$env_vars)
ex_pt <- cast_explain(
  fit,
  newdata = test_df[1:120, ],
  future_data = ex$future[ex$partition == "holdout", ][1:120, ],
  vars = clim_vars,
  data = train_df,
  model = "smooth",
  peer_models = c("maxent", "glm"),
  peer_weight = 0.30,
  folds = fold_tr,
  mode = "both",
  n_boot = 20L,
  threshold = 0.80,
  min_change = 0.01
)
summary(ex_pt)
plot(ex_pt, type = "distribution")

# 3. Stage 4: Stream 5-layer attribution & trend-confidence GeoTIFF across rasters
r_ex <- cast_explain_raster(
  fit,
  current_raster = current_r[[fit$env_vars]],
  future_raster = future_r[[clim_vars]],
  vars = clim_vars,
  data = train_df,
  model = "smooth",
  peer_models = c("maxent", "glm"),
  peer_weight = 0.30,
  folds = fold_tr,
  n_boot = 20L,
  threshold = 0.80,
  min_change = 0.01,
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

> Q, L. (2026). *castSDM: Counterfactual Explanation and Spatial Reliability for Species Distribution Models*. R package version 0.84.0. https://github.com/EldonQ/castSDM

## License

GPL (>= 3). See [DESCRIPTION](DESCRIPTION).
