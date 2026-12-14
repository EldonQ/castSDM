# castSDM 0.84.0

- **Substantive Change Masking (`min_change = 0.01`) & Plain Ecological Labels**:
  Added `min_change = 0.01` to `cast_explain()` and `cast_explain_raster()` so
  trivial background suitability fluctuations (`|delta_p| < min_change`) are
  labeled `"negligible_change"` (code `2`, displayed as `"No major change"`),
  focusing directional confidence maps (`"Confident gain"`, `"Confident loss"`,
  `"Uncertain"`) on ecologically meaningful shifts. Updated package plots to use
  plain ecological terminology.

# castSDM 0.83.0

- **Continuous Smooth Counterfactual Attribution & 0.70/0.30 Smooth Consensus**:
  Updated `cast_explain()` and `cast_explain_raster()` defaults to use the
  continuous smooth ensemble (`model = "smooth"`, equal-weight `GAM + MaxEnt + GLM`)
  with continuous smooth peers (`peer_models = c("maxent", "glm")`, excluding
  step-function tree noise from `RF` and `GBM`) and empirical consensus
  weighting (`peer_weight = 0.30`, giving `0.70 * resample + 0.30 * peer` for
  strictly monotonic 7-bin calibration and superior early-warning ROC-AUC).

# castSDM 0.82.0

- **Five Modeling Engines & 4-Peer Consensus Zoning**: Registered quadratic
  binomial `glm` and boosted regression trees `gbm` in the learner engine
  registry (`cast_fit()`, `cast_predict()`, `cast_evaluate()`, `plot()`), and
  upgraded default cross-engine peer consensus in `cast_explain()` and
  `cast_explain_raster()` from 2 peers (`maxent`, `rf`) to 4 peers (`maxent`,
  `rf`, `glm`, `gbm`) for smoother 5-level `{0, 0.25, 0.50, 0.75, 1.00}` voting.

# castSDM 0.81.0

- **Aligned Documentation & Plot Labels**: Streamlined package `DESCRIPTION`,
  `README.md`, package vignette, roxygen documentation, and default
  `plot.cast_explanation()` / `plot.cast_explanation_raster()` titles to use
  standardized SDM counterfactual climate attribution and model-consensus
  uncertainty zoning terminology, backed by the 20 virtual-species ground-truth
  and 83 real-species standard holdout benchmarks. All 29 exported functions,
  output columns, and numerical behaviors remain unchanged.

# castSDM 0.80.0

- **Unified Counterfactual Explanation & Spatial Reliability**: Added
  `cast_explain()`, `cast_explain_raster()`, `print.cast_explanation()`,
  `summary.cast_explanation()`, `plot.cast_explanation()`,
  `print.cast_explanation_raster()`, and `plot.cast_explanation_raster()` to
  compute site-specific G-computation environmental contrasts (`delta_p`,
  `delta_link`) while quantifying response-direction reliability via
  spatial-block-stratified repeated refits and peer SDM engine agreement
  (`"reliable_increase"`, `"uncertain"`, `"reliable_decrease"`).
- **Updated Bundled Example Species (`Schizopygopsis pylzovi`)**: Replaced the
  legacy `schizothoracinae` fixture with verified single-species data for
  *Schizopygopsis pylzovi* (`extdata/schizopygopsis_pylzovi`, matching the
  manuscript case study across `bio04`, `topo_chinadem_elev`, `bio02`, and
  `bio15`).
- **Package-Wide Simplification & Cleanup**: Removed the superseded
  `cast_deconfound()` module, wired `cast_figures()` directly to
  `cast_explain()` / `cast_explain_raster()` panels, dropped dead code
  (`.cast_support_rows()`), removed duplicate refit prediction passes in
  `R/explain.R`, consolidated 14 micro-files into parent modules, and
  extracted helper functions across `cast_fit()`, `cast_evaluate()`,
  `cast_run()`, and `cast_figures()`.
- **Documentation & Visual Identity**: Added a minimalist vector hex logo
  (`man/figures/logo.svg` and `man/figures/logo.png`), updated the vignette and
  citation metadata, and redesigned the GitHub `README.md`.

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
