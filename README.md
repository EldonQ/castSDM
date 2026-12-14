# castSDM <img src="man/figures/logo.svg" align="right" height="145" alt="castSDM logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml)
[![Version](https://img.shields.io/badge/version-0.80.0-0F4D92.svg)](DESCRIPTION)
[![R >= 4.1.0](https://img.shields.io/badge/R-%E2%89%A5%204.1.0-2A9D8F.svg)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-334155.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Counterfactual Environmental Explanation and Spatial Reliability for Species Distribution Models.**

`castSDM` keeps the complete, leak-free standard SDM pipeline intact while seamlessly attaching **site-specific G-computation counterfactual environmental explanation** (`cast_explain()`, `cast_explain_raster()`) and **training-only spatial direction reliability diagnostics** (`20` spatial-block-stratified repeated refits paired with cross-engine voting across `GAM`, `MaxEnt`, and `RF`).

---

## Why castSDM?

High validation AUC on contemporary occurrence data does not guarantee that a species distribution model learns stable environmental response directions or produces reliable climate-change maps everywhere:

- **Coordinate smoothing reverses climate effects**: Adding unconstrained 2D geographic spline terms (`s(lon, lat)`) competes with macroclimatic gradients, flipping multi-scenario response directions even when held-out AUC exceeds `0.98`.
- **Traditional Partial Dependence Plots (`PDP`) ignore local context**: Averaging non-target terrain, hydrology, and soil covariates across a whole study region misidentifies local suitability-shift hotspots under real landscape heterogeneity.
- **Asymptotic intervals miss extrapolation flips**: Single-fit 95% confidence intervals and environmental-distance metrics fail to separate stable climate responses from high-risk sign-reversal zones when forecasting without future observations.

`castSDM` solves these issues at the downstream explanation layer without disrupting standard SDM screening, spatial cross-validation, or multi-scenario mapping.

---

## Verified Empirical Highlights

Across **83 real China climate-active species** (6 taxonomic classes; **5,482,332** grid-scenario rows across 52 strictly converged species), **84-species variable screening comparisons**, and **20 virtual species** ground-truth landscapes:

| Diagnostic Criterion | `castSDM` | Traditional Baseline | Outcome |
| :--- | :---: | :---: | :--- |
| Cross-region direction agreement (joint scenarios) | **91.3%** (`1/30` full flips) | `Spatial GAM+s(x,y)`: `75.9%` (`6/25` full flips) | Recovers confounded response directions |
| Local shift hotspot ranking (2085 SSP5-8.5, single) | **ρ = 0.815** (`MAE 0.0258`) | `Traditional PDP`: `ρ = 0.452` (`MAE 0.0346`) | Wins **76/88 (86.4%)** real-species comparisons |
| Local shift hotspot ranking (2085 SSP5-8.5, joint) | **ρ = 0.786** (`MAE 0.0595`) | `Traditional PDP`: `ρ = 0.590` (`MAE 0.0695`) | Wins **20/30** ranking & **21/30** MAE comparisons |
| Training-only early-warning ROC-AUC (`≥ 80%` agree) | **0.851** (Resample, joint) | `GAM 95% CI`: `0.559` \| `MESS`: `0.739` | Detects hidden cross-region direction instability |
| Reliability screening trade-off (default `≥ 80%` unified) | **97.1%** agree at **86.3%** area | `GAM 95% CI`: `97.5%` agree at **39.5%** area | Over `2×` spatial coverage at equivalent rigor |
| Upstream screening closure (`84` real species) | `78/84` conv., `81/84` climate | `KCI`: `42/84` conv. \| `HITON-PC`: `61/84` climate | `4` compact predictors, `94.3%` joint agreement |

---

## Four-Stage Architecture & Core Functions

| Workflow Stage | Responsibility | Core Functions | Key Outputs |
| :--- | :--- | :--- | :--- |
| **Stage 1. Data & Raster Preparation** | Standardize occurrences, spatial thinning, adaptive background sampling, and study-area grids | `cast_prepare()`, `cast_thin()`, `cast_background()`, `cast_study_area()` | Clean presence/background frames and aligned environmental rasters |
| **Stage 2. Standard SDM & Projection** | Training-only collinearity + BIC screening, multi-engine fitting, spatial CV, and scenario mapping | `cast_select()`, `cast_fit()`, `cast_cv()`, `cast_evaluate()`, `cast_predict()` | Screened predictors, AUC/TSS/Brier metrics, current & multi-scenario suitability, range gain/loss |
| **Stage 3. Causal Explanation & Reliability** | Per-site G-computation intervening on target drivers while holding non-climate habitat fixed; 20 spatial-block refits + peer-engine voting | `cast_explain()`, `cast_explain_raster()` | Single- and joint-driver causal shifts (`delta_p`, `delta_link`), resample/engine consistency, reliability grade |
| **Stage 4. Standardized Maps & Export** | Block-streaming raster writes (`FLT4S` GeoTIFF) and unified ecological maps with optional basemap insets | `cast_explain_raster()`, `plot()`, `cast_figures()`, `summary()` | Environmental change, G-computation suitability shift, continuous consistency, and 3-tier reliability zones |

---

## Installation

Install the development version directly from GitHub:

```r
# install.packages("remotes")
remotes::install_github("EldonQ/castSDM")
```

To enable all modeling engines (`GAM`, `MaxEnt`, `Random Forest`) and raster/cartographic plotting:

```r
install.packages(c("mgcv", "maxnet", "ranger", "terra", "sf", "ggplot2", "patchwork", "pROC"))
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

# 1. Stage 2: Leak-free screening, multi-engine fitting & spatial evaluation
sel <- cast_select(train_df, response = "presence", method = "collinear_bic",
                   env_vars = ex$variables)
fit <- cast_fit(train_df, screen = sel, models = c("gam", "maxent", "rf"),
                gam_backend = ex$fit_settings$gam_backend, seed = 42)
ev  <- cast_evaluate(fit, test_df, threshold_method = "max_tss")

# 2. Stage 3: Site-level G-computation & training-only direction reliability
clim_vars <- intersect(ex$climate_vars, fit$env_vars)
ex_pt <- cast_explain(
  fit,
  newdata = test_df[1:120, ],
  future_data = ex$future[ex$partition == "holdout", ][1:120, ],
  vars = clim_vars,
  data = train_df,
  model = "gam",
  peer_models = c("maxent", "rf"),
  folds = fold_tr,
  mode = "both",
  n_boot = 20L,
  threshold = 0.80
)
summary(ex_pt)
plot(ex_pt, type = "distribution")

# 3. Stage 4: Stream 5-layer explanation & reliability GeoTIFF across rasters
r_ex <- cast_explain_raster(
  fit,
  current_raster = current_r[[fit$env_vars]],
  future_raster = future_r[[clim_vars]],
  vars = clim_vars,
  data = train_df,
  model = "gam",
  peer_models = c("maxent", "rf"),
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

> Q, L. (2026). *castSDM: Counterfactual Explanation and Spatial Reliability for Species Distribution Models*. R package version 0.80.0. https://github.com/EldonQ/castSDM

## License

GPL (>= 3). See [DESCRIPTION](DESCRIPTION).
