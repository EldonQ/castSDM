# castSDM

**Debiased Causal Shift Effects for Species Distribution Models.**

`castSDM` is a general-purpose, taxon- and region-agnostic SDM package pairing a lean, leak-free SDM backbone (`RF`, `MaxEnt`, `GAM`) with **Spatial Cross-Fitted Doubly-Robust Shift-Intervention Causal Inference (`DR-Shift` / `DR-Learner`)**.

## Core Causal Innovation: `DR-Shift`

Standard SDM projections compare $\hat{f}(X^\delta) - \hat{f}(X)$ as a plug-in difference, which suffers from regularization bias and ignores confounding/overlap structure, while linear DML slopes ($\theta$) cancel out across unimodal ecological niches.

`castSDM` implements one unified, general-purpose causal estimator (`cast_causal_shift()`, `predict()`, `cast_causal_shift_raster()`, `plot()`):
- **Nonparametric & Unimodal-Safe**: Estimates the shift-intervention estimand $\psi(\delta) = \mathbb{E}[Y(X^\delta) - Y(X)]$ via out-of-fold spatial cross-fitted orthogonal pseudo-outcomes:
  $$\phi_i(\delta) = \big[\hat{m}^{(-k)}(X_i^\delta) - \hat{m}^{(-k)}(X_i)\big] + \big[\hat{r}^{(-k)}(X_i) - 1\big]\big[Y_i - \hat{m}^{(-k)}(X_i)\big]$$
- **Zero Dataset or Variable Hardcoding**: Works for any species, any region, any predictor naming convention, and any additive shift or scenario `data.frame` without manual DAGs or regex heuristics.
- **Spatial Cluster-Robust Inference & Heterogeneity (`DR-Learner`)**: Computes spatial cluster-robust SEs/CIs and fits a smooth DR-Learner surface to map where suitability increases, decreases, or remains statistically uncertain.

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

# 2. Debiased Spatial DR-Shift Causal Inference (single driver or scenario)
dr <- cast_causal_shift(run, shift = c(bio01 = 2.0), num_threads = 4)
summary(dr)
plot(dr) # Heterogeneous shift curve + 95% cluster CI

# 3. Map spatially varying DR-Shift effects across landscape
dr_map <- cast_causal_shift_raster(dr, current_raster, filename = "results/dr_shift.tif")
plot(dr, raster = dr_map, basemap = "world")
```

## License

GPL (>= 3).
