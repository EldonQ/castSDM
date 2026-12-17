# castSDM <img src="man/figures/logo.svg" align="right" height="145" alt="castSDM logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EldonQ/castSDM/actions/workflows/R-CMD-check.yaml)
[![Version](https://img.shields.io/badge/version-0.91.0-0F4D92.svg)](DESCRIPTION)
[![R >= 4.1.0](https://img.shields.io/badge/R-%E2%89%A5%204.1.0-2A9D8F.svg)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-334155.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Site-Level Counterfactual Climate Attribution and Statistical Uncertainty for Species Distribution Models.**

`castSDM` integrates a leak-free spatial species distribution modeling (SDM) backbone (`GAM`, `MaxEnt`, `Random Forest`, `GLM`, and `GBM`) with unified downstream counterfactual climate attribution (`cast_explain()`, `cast_explain_raster()`):

- **Exact model consistency**: Suitability projections, habitat gain/loss summaries, and counterfactual climate effects (`Δp`) are computed from the exact same fitted model (`model = "smooth"` equal-weight `GAM + MaxEnt + GLM`, or any single engine).
- **Local environmental context**: Counterfactual climate shifts are evaluated by replacing climate predictors in situ while keeping local terrain, soil, hydrology, and land-cover covariates unchanged.
- **Separated uncertainty sources**: Sampling uncertainty is quantified via spatial-block bootstrap confidence intervals (`ci_lower`, `ci_upper`, `boot_se`, `boot_direction` at `conf_level = 0.95`), strictly separated from cross-algorithm structural uncertainty (`model_sd`, `model_sign_agreement`).

---

## Core Workflow

| Stage | Purpose | Core Functions |
| :--- | :--- | :--- |
| **1. Data & Study Area** | Standardize occurrences, spatial thinning, accessible-area masking, and background sampling | `cast_prepare()`, `cast_thin()`, `cast_study_area()`, `cast_background()` |
| **2. Leak-Free SDM** | Training-only collinearity (`|r| <= 0.7`, `VIF <= 5`) + BIC screening, 5-engine fitting, spatial CV, and evaluation | `cast_select()`, `cast_fit()`, `cast_cv()`, `cast_evaluate()`, `cast_predict()` |
| **3. Counterfactual Attribution** | Single- and joint-factor climate G-computation with spatial-block bootstrap CIs and cross-model spread | `cast_explain()` |
| **4. Unified Spatial Maps** | Block-streamed 8-layer `SpatRaster` (`suitability_current`, `suitability_future`, `suitability_change`, `boot_se`, `boot_direction`, `boot_sign_agreement`, `model_sd`, `model_sign_agreement`) | `cast_explain_raster()`, `plot()`, `summary()` |

---

## Installation

```r
# install.packages("remotes")
remotes::install_github("EldonQ/castSDM")
```

To enable all five modeling engines and raster plotting:

```r
install.packages(c("mgcv", "maxnet", "ranger", "gbm", "terra", "sf", "ggplot2", "patchwork", "pROC"))
```

---

## Quick Start

```r
library(castSDM)
library(terra)

ext_dir   <- system.file("extdata/schizopygopsis_pylzovi", package = "castSDM")
ex        <- readRDS(file.path(ext_dir, "records.rds"))
train_df  <- ex$data[ex$partition == "train", c("lon", "lat", "presence", ex$variables)]
test_df   <- ex$data[ex$partition == "holdout", c("lon", "lat", "presence", ex$variables)]
fold_tr   <- ex$fold[ex$partition == "train"]
current_r <- rast(file.path(ext_dir, "current.tif"))
future_r  <- rast(file.path(ext_dir, "future.tif"))

# 1. Leak-free screening, 5-engine fitting & spatial evaluation
sel <- cast_select(train_df, response = "presence", method = "collinear_bic",
                   env_vars = ex$variables)
fit <- cast_fit(train_df, screen = sel,
                gam_backend = ex$fit_settings$gam_backend, seed = 42)
ev  <- cast_evaluate(fit, test_df, threshold_method = "max_tss")

# 2. Point-level counterfactual climate attribution & bootstrap CIs
clim_vars <- intersect(ex$climate_vars, fit$env_vars)
ex_pt <- cast_explain(
  fit,
  newdata = test_df[1:120, ],
  future_data = ex$future[ex$partition == "holdout", ][1:120, ],
  vars = clim_vars,
  data = train_df,
  model = "smooth",
  folds = fold_tr,
  mode = "both",
  n_boot = 50L,
  conf_level = 0.95
)
summary(ex_pt)
plot(ex_pt, type = "distribution")

# 3. Unified 8-layer suitability, attribution & uncertainty raster
thr <- ev$metrics$tss_threshold[ev$metrics$model == "gam"]
r_ex <- cast_explain_raster(
  fit,
  current_raster = current_r[[fit$env_vars]],
  future_raster = future_r[[clim_vars]],
  vars = clim_vars,
  data = train_df,
  model = "smooth",
  folds = fold_tr,
  n_boot = 50L,
  conf_level = 0.95,
  suitability_threshold = thr,
  filename = "cast_explain_outputs.tif"
)
plot(r_ex, type = "triptych")
```

## License

GPL (>= 3)
