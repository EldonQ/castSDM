# castSDM

**Spatial Deconfounding for Causal Species Distribution Models.**

`castSDM` is a general-purpose, taxon- and region-agnostic SDM package pairing a lean, leak-free SDM backbone (`RF`, `MaxEnt`, `GAM`) with **Nonlinear Spatial+ Deconfounding** (`mgcv`-native; Dupont, Wood & Augustin 2022; Dupont & Augustin 2024; Gilbert et al. 2026).

## Core Causal Innovation: `cast_deconfound()` (Nonlinear Spatial+)

Correlative SDMs frequently mistake unmeasured smooth spatial processes (dispersal barriers, biogeographic history, sampling intensity) for environmental suitability, distorting nonlinear response curves and biasing climate-change projections. `castSDM` integrates one unified, wheel-reinvention-free spatial deconfounding workflow (`cast_deconfound()`, `predict()`, `cast_deconfound_raster()`, `plot()`):

- **Causal Identifiability Diagnostic ($R^2_{\text{local}}$)**: Quantifies each predictor's local non-spatial variance share orthogonal to smooth geography and warns transparently when collinearity limits causal identifiability.
- **Debiased Nonlinear Response Curves**: Residualizes penalized spline bases against a shared thin-plate spatial spline `s(lon, lat)` via `mgcv::smoothCon()` + `gam(..., paraPen = ...)` to recover unconfounded response curves with analytical 95% Bayesian confidence intervals.
- **Decoupled Raster Mapping & Confounding Bias Contrast**: Analytically separates the unmeasured spatial confounder field $g(s)$, pure abiotic niche suitability, causal future-climate change, and naive-vs-causal projection bias across high-resolution GeoTIFFs.

## Standard SDM Backbone & Interactive Explorer

- **Preference-ordered collinearity & BIC screening** (`cast_select()`, Dormann et al. 2013; Benito 2024).
- **Automatic nested spatial CV & AOA/MESS extrapolation diagnostics** (`cast_cv()`, `cast_evaluate()`, `cast_diagnose()`).
- **Fast bounded-memory float32 ZSTD scenario engine** (`cast_compare()`, `cast_figures()`).
- **Interactive Shiny Explorer** (`cast_app()`).

## Core Workflow

```r
library(castSDM)

# 1. Leak-free spatial SDM training & validation
protocol <- cast_protocol(
  models = c("rf", "maxent", "gam"),
  select_method = "collinear_bic",
  cv_k = 5,
  num_threads = 4,
  seed = 42
)
run <- cast_run(species_data, protocol = protocol, output_dir = "results/training")

# 2. Nonlinear Spatial+ Deconfounding & Identifiability Diagnostics
dc <- cast_deconfound(run)
plot(dc, type = "diagnostics")
plot(dc, type = "curves")

# 3. Stream deconfounded suitability & climate-change bias across rasters
r_dc <- cast_deconfound_raster(dc, current_raster, future_raster,
                               filename = "results/deconfounded.tif")
plot(dc, type = "maps", raster = r_dc, basemap = "world")
```

## License

GPL (>= 3).
