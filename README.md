# castSDM <img src="man/figures/logo.svg" align="right" height="145" alt="castSDM logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml)
[![Version](https://img.shields.io/badge/version-0.81.0-0F4D92.svg)](DESCRIPTION)
[![R >= 4.1.0](https://img.shields.io/badge/R-%E2%89%A5%204.1.0-2A9D8F.svg)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-334155.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Site-Level Counterfactual Climate Attribution and Model-Consensus Reliability for Species Distribution Models.**

`castSDM` preserves a leak-free, standard species distribution modeling (SDM) backbone while attaching two intuitive downstream modules (`cast_explain()`, `cast_explain_raster()`): **site-level counterfactual climate attribution via G-computation** (holding local non-climate terrain, hydrology, soil, and land-cover covariates fixed in place) and **training-only model-consensus uncertainty zoning** (`20` spatial-block-stratified resamples combined with peer voting across `GAM`, `MaxEnt`, and `RF`).

---

## Why castSDM?

High holdout AUC on contemporary occurrence data shows that a model discriminates suitable from unsuitable habitat, but standard workflows leave three practical gaps during climate-change interpretation:

- **Traditional Partial Dependence Plots (`PDP`) ignore local site context**: Averaging non-target terrain, soil, and hydrology covariates globally across the whole study region misidentifies site-level climate response hotspots under heterogeneous landscapes.
- **Local linear slopes (`s(1 - s)`) fail across niche optima**: Evaluating first derivatives of the link function yields out-of-bound probability shifts and sign reversals when climatic regimes cross species thermal or moisture optima.
- **Single-fit intervals and environmental distances lack practical reliability bounds**: Asymptotic 95% confidence intervals discard most of the landscape (`26.5%–39.5%` coverage), whereas environmental distance metrics alone fail to identify where climate response direction flips under model uncertainty.

`castSDM` addresses all three gaps at the downstream explanation layer without disrupting standard SDM variable screening, spatial cross-validation, or multi-scenario mapping.

---

## Verified Empirical Highlights

Across **20 virtual China species** (`virtualspecies` known ground-truth climate shifts under 2085 SSP5-8.5), **83 real China climate-active species** spanning 6 taxonomic classes, and **2 end-to-end case studies**:

| Diagnostic Criterion | `castSDM` | Baseline / Comparator | Key Outcome |
| :--- | :---: | :---: | :--- |
| Ground-truth single-driver attribution (20 virtual spp., `n = 40`) | **ρ = 0.875** (`RMSE 0.025`) | `PDP`: `0.689` \| `RF`: `0.304` \| `Slope`: `-0.110` | Accurately recovers true local shift gradients |
| Ground-truth joint climate attribution (20 virtual spp., `n = 20`) | **ρ = 0.765** (`RMSE 0.064`) | `PDP`: `0.714` \| `RF`: `0.307` \| `Slope`: `-0.237` | Robust under multi-driver nonlinear shifts |
| Consensus mask vs. true shift direction (virtual joint) | **84.1%** acc at **66.8%** area | `All`: `72.2%` \| `Env. Dist Top 50%`: `71.7%` \| `CI`: `26.5%` area | Over `2.5×` coverage of `95% CI`; flagged `<70%` = `42.8%` |
| Standard spatial holdout across 83 real species (`ok_A`, `n = 77`) | **AUC 0.983**, **Brier 0.0466** | `MaxEnt`: `AUC 0.982`, `Brier 0.0845` \| `RF`: `0.982`, `0.0462` | Matches top discrimination with nearly half MaxEnt error |
| Real-species single-core desktop case studies (*E. amurensis*, *S. pylzovi*) | **57.4 s** / **40.3 s** | Multi-stage manual scripting | Full fitting, projection, attribution & GeoTIFF zoning |

---

## Four-Stage Architecture & Core Functions

| Workflow Stage | Responsibility | Core Functions | Key Outputs |
| :--- | :--- | :--- | :--- |
| **Stage 1. Data & Raster Preparation** | Standardize occurrences, spatial thinning, adaptive background sampling, and study-area grids | `cast_prepare()`, `cast_thin()`, `cast_background()`, `cast_study_area()` | Clean presence/background frames and aligned environmental rasters |
| **Stage 2. Standard SDM & Projection** | Training-only collinearity (`|r| <= 0.7`, `VIF <= 5`) + BIC screening, multi-engine fitting, spatial CV, and scenario mapping | `cast_select()`, `cast_fit()`, `cast_cv()`, `cast_evaluate()`, `cast_predict()` | Screened predictors, AUC/TSS/Brier metrics, current & multi-scenario suitability, range gain/loss |
| **Stage 3. Climate Attribution & Consensus** | Site-level G-computation intervening on target drivers while holding non-climate habitat fixed; 20 spatial-block refits + peer-engine voting | `cast_explain()`, `cast_explain_raster()` | Single- and joint-driver counterfactual shifts (`delta_p`, `delta_link`), resample/engine agreement, consensus grade |
| **Stage 4. Standardized Maps & Export** | Block-streaming raster writes (`FLT4S` GeoTIFF) and unified ecological maps with optional basemap insets | `cast_explain_raster()`, `plot()`, `cast_figures()`, `summary()` | Environmental change, counterfactual shift, continuous consensus, and 3-tier reliability zones |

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

# 2. Stage 3: Site-level G-computation attribution & model-consensus reliability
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

# 3. Stage 4: Stream 5-layer attribution & consensus reliability GeoTIFF across rasters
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

> Q, L. (2026). *castSDM: Counterfactual Explanation and Spatial Reliability for Species Distribution Models*. R package version 0.81.0. https://github.com/EldonQ/castSDM

## License

GPL (>= 3). See [DESCRIPTION](DESCRIPTION).
