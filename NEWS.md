# castSDM 0.80.0

- **Unified Counterfactual Explanation & Spatial Reliability**: Added
  `cast_explain()`, `cast_explain_raster()`, `print.cast_explanation()`,
  `summary.cast_explanation()`, `plot.cast_explanation()`,
  `print.cast_explanation_raster()`, and `plot.cast_explanation_raster()` to
  compute site-specific G-computation environmental contrasts (`delta_p`,
  `delta_link`) while quantifying response-direction reliability via
  spatial-block-stratified repeated refits and peer SDM engine agreement
  (`"reliable_increase"`, `"uncertain"`, `"reliable_decrease"`).
- **Standard Four-Stage Pipeline Preserved**: Kept leak-free collinearity and
  BIC screening (`cast_select()`), density-adaptive spatial blocking and
  nested CV (`cast_cv()`), multi-engine fitting (`cast_fit()`), evaluation
  (`cast_evaluate()`), and scenario projection (`cast_predict()`) intact while
  integrating optional `deconfound` evaluation across CV folds and raster maps.
- **Refactored Explanation Internals**: Consolidated `.cast_resolve_engine()`,
  `.cast_fit_refits()`, `.cast_vote_ensemble()`, `.cast_classify_reliability()`,
  `.cast_explain_palette()`, and `.cast_validate_explain_rasters()` in
  `R/explain.R`, eliminating duplicate refit prediction passes during
  counterfactual scoring.
- **Documentation & Visual Identity**: Added a minimalist vector hex logo
  (`man/figures/logo.svg` and `man/figures/logo.png`), updated the package
  vignette to the v0.80.0 counterfactual workflow, updated citation metadata,
  and redesigned the GitHub `README.md`.

# castSDM 0.70.0

- **Methodological Pivot to Nonlinear Spatial+ (`cast_deconfound()`)**: Replaced
  `DR-Shift` (`cast_causal_shift()` / `cast_causal_shift_raster()`) with
  `mgcv`-native basis-level **Nonlinear Spatial+ spatial deconfounding**
  (Dupont, Wood & Augustin 2022 *Biometrics*; Dupont & Augustin 2024 *JABES*;
  Gilbert et al. 2026 *JRSS-A*) via `cast_deconfound()`,
  `predict.cast_deconfound()`, `cast_deconfound_raster()`, and
  `plot.cast_deconfound()`.
- Shared a deterministic thin-plate spatial spline basis across Stage 1 and
  Stage 2 so the unmeasured spatial confounder $g(s)$ collapses algebraically to
  a single coefficient vector (`max_ident_err < 1e-13`) and streams cleanly
  across high-resolution GeoTIFFs.
- Added $R^2_{\text{local}}$ causal identifiability diagnostics (flagging highly
  spatially collinear predictors automatically), 95% analytical Bayesian CI
  response curves vs naive SDM, and confounding bias climate-projection maps.
- Made `cast_workflow()`, `cast_app()`, and the bundled workflow template
  completely region- and dataset-agnostic (`custom_mask` + `layer_manifest`),
  removing remaining region-specific defaults and unused internal helpers/docs.

# castSDM 0.62.0

- Removed pseudo-counterfactual `effect_tier` / `credibility` labels across
  comparison, attribution, and map products; streamlined exports to 29 core
  functions and set default `workers = 1L` with commit-RAM guards.

# castSDM 0.61.0

- Unified SDM training/screening (`cast_select`, `cast_cv`, `cast_fit`,
  `cast_compare`) and memory-bounded `FLT4S` ZSTD GeoTIFF streaming.

# castSDM 0.60.0

- Added preference-ordered collinearity + BIC screening (`collinear`,
  `collinear_bic`), nested spatial CV, and multivariate positivity/AOA masking.
