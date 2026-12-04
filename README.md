# castSDM

**Counterfactual Spatial Effect Maps for Species Distribution Models.**

`castSDM` is a general-purpose, taxon- and region-agnostic SDM package built around a single core idea: **mapping pixel-level counterfactual environmental effects alongside their empirical support (positivity) overlap and cross-model structural agreement.**

## Why castSDM?

Standard SDM pipelines focus on mapping current suitability and subtracting a future suitability map. `castSDM` pairs a lean, leak-free SDM backbone (`RF`, `MaxEnt`, `GAM`) with dedicated **counterfactual / causal spatial effect mapping**:

1. **Counterfactual Effect Maps (`cast_effect_map()`, `cast_attribution()`, `cast_compare()`)**:
   - Estimate pixel-level suitability effects $\Delta_m(s) = \hat{f}_m(X_1(s)) - \hat{f}_m(X_0(s))$ for real scenario shifts, single-driver interventions `do(X_j = X_j + delta)`, or 2 × 2 factorial group decompositions (main + interaction effects).
2. **Positivity / Training-Support Overlap**:
   - Flag where baseline and counterfactual environments remain inside the observed training support versus extrapolating beyond empirical data.
3. **Within-Model Cross-Algorithm Agreement & Spread**:
   - Compute directional sign agreement and paired effect SD across `RF`, `MaxEnt`, and `GAM` *after* taking within-model contrasts, exposing where structural model choices agree or conflict.
4. **General, Fast, Leak-Free SDM Backbone**:
   - **Preference-ordered collinearity & BIC screening** (`cast_select()`, inspired by Dormann et al. 2013 & Benito 2024): drops zero-signal noise, prunes pairwise `|r| <= 0.7` and `VIF <= 5` in univariate-response preference order (with optional generic `preference_order`), and optionally applies forward conditional BIC (`method = "collinear_bic"`).
   - **Automatic parallel nested spatial CV** (`cast_cv()` / `cast_run()`): fold-local screening prevents selection leakage and distributes folds across CPU cores automatically.
   - **Fast bounded-memory raster engine**: `FLT4S` + `ZSTD` tiled GeoTIFFs, empty-block skipping, and metadata-indexed caching.
   - **Auto-zoomed global mapping**: `basemap = "world"` zooms automatically to any study area on Earth.

> **Scientific scope**: Observational presence–background SDMs estimate *model-conditional counterfactual suitability effects*. Causal interpretation additionally requires standard identification assumptions (no unmeasured confounding, consistency, and positivity), which is why `castSDM` reports empirical support overlap and cross-model structural agreement on every map.

## Installation

```r
install.packages("remotes")
remotes::install_github("EldonQ/castSDM")
install.packages(c("ranger", "maxnet", "mgcv", "pROC", "blockCV", "FNN", "sf", "terra", "ggplot2"))
```

## Core Workflow

```r
library(castSDM)

# 1. Declare a general, leak-free protocol (works for any species & region)
protocol <- cast_protocol(
  models = c("rf", "maxent", "gam"),
  select_method = "collinear_bic",   # preference-ordered |r|<=0.7, VIF<=5 + BIC
  cv_k = 5,
  num_threads = 4,
  seed = 42
)

# 2. Spatial hold-out, fold-local screening, parallel spatial CV & full refit
run <- cast_run(species_data, protocol = protocol, output_dir = "results/training")
cast_diagnose(run)$holdout

# 3a. Scenario counterfactual effect map (paired or 2x2 factorial)
cmp <- cast_compare(
  run,
  current = current_raster,
  future  = list(ssp585 = future_raster),
  groups  = list(climate = changing_vars),
  mask    = study_mask,
  output_dir = "results/comparison",
  resources  = list(cores = 4, workers = 2, memory_mb = 4096)
)
summary(cmp)

# 3b. Single-driver intervention effect map: do(bio01 = bio01 + 2)
eff <- cast_effect_map(
  run$fit_full,
  current_stack = current_raster,
  drivers = "bio01",
  shift = 2.0,
  filename = "results/effect_bio01_plus2.tif"
)
cast_plot_effect_map(
  "results/effect_bio01_plus2.tif",
  layer = "effect_bio01",
  title = "Counterfactual effect of +2 C (bio01)",
  legend = "dHSS",
  signed = TRUE,
  basemap = "world"
)
```

## License

GPL (>= 3).
