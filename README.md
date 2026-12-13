# castSDM

**Counterfactual Environmental Explanation and Spatial Reliability for Species Distribution Models.**

`castSDM` keeps the complete, leak-free standard SDM pipeline (`cast_select()`, `cast_fit()`, `cast_cv()`, `cast_evaluate()`, `cast_predict()`) intact while unifying **G-computation counterfactual environmental explanation** with **spatial-block repeated-refit and cross-engine response direction consistency** (`cast_explain()`, `cast_explain_raster()`).

## Core Innovation: Unified Counterfactual Explanation & Spatial Reliability

High predictive AUC does not guarantee reliable environmental-change explanations: across 43 real China species, high-AUC models can even flip predicted response directions across independent samples while single-fit confidence intervals and environmental-distance metrics fail to warn users. `castSDM` solves this directly inside the standard workflow:

- **Standard SDM Backbone Preserved**: Collinearity/BIC variable screening (`cast_select()`), density-adaptive spatial blocking & nested CV (`cast_cv()`), `RF` / `MaxEnt` / `GAM` fitting (`cast_fit()`), and MESS/AOA extrapolation diagnostics (`cast_predict()`).
- **Site-Specific G-Computation (`cast_explain()`)**: Intervenes on target climate/environmental predictors at each site while holding remaining local conditions fixed, avoiding out-of-support synthetic combinations of traditional partial dependence plots (`PDP`).
- **Spatial Response Direction Consistency**: Quantifies site-level and scenario-level response-direction reproducibility across spatial-block-stratified repeated refits and peer SDM engines (`RF`, `MaxEnt`, `GAM`), calibrating true out-of-sample direction agreement and flagging uncertain zones.
- **Three Unified Core Map Outputs (`cast_explain_raster()` & `plot()`)**: Streams five-layer GeoTIFF outputs and renders triptych maps of **(1) environmental change**, **(2) G-computation suitability response**, and **(3) response direction consistency** (`reliable_increase` / `uncertain` / `reliable_decrease`).

## Core Workflow

```r
library(castSDM)

# 1. Standard leak-free spatial SDM training & validation
protocol <- cast_protocol(
  models = c("rf", "maxent", "gam"),
  select_method = "collinear_bic",
  cv_k = 5,
  num_threads = 4,
  seed = 42
)
run <- cast_run(species_data, protocol = protocol, output_dir = "results/training")

# 2. G-computation counterfactual explanation + repeated-refit reliability
ex <- cast_explain(run, newdata = site_now, future_data = site_future, mode = "both")
print(ex)
plot(ex, type = "distribution")

# 3. Stream & map the 3 core spatial outputs across high-resolution rasters
r_ex <- cast_explain_raster(run, current_raster, future_raster,
                            filename = "results/explain_triptych.tif")
plot(r_ex, type = "triptych", basemap = "china")
```

## License

GPL (>= 3).
