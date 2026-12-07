# castSDM 0.61.0

- Replace heuristic causal tiers (`cast_tiers()` / `cast_overcontrol()`),
  linear Robinson DML (`cast_dml()`), and `cast_collinearity_shift()` with
  one unified, dataset-agnostic causal innovation: Spatial Cross-Fitted
  Doubly-Robust Shift-Intervention SDM (`cast_causal_shift()`,
  `predict.cast_causal_shift()`, `cast_causal_shift_raster()`, and
  `plot.cast_causal_shift()`), estimating debiased global and spatially
  heterogeneous shift effects for arbitrary nonlinear/unimodal niches without
  variable-name regexes.
- Fix parallel cluster worker bootstrapping (`scenario-workers.R`) so
  `test_local()` / `pkgload::load_all()` development sessions pass parallel
  baseline tests cleanly.
- Update Shiny workflow setup (`app-workflow.R`) to expose `collinear` and
  `collinear_bic` screening options.
- Apply lossless prediction and I/O speedups: raise default RF chunk budget
  to 512 MB, raise adaptive scenario `block_size` ceiling to 1,000,000 cells,
  store temporary scenario cache blocks uncompressed (`compress = FALSE`),
  and use ZSTD compression for display rasters.

# castSDM 0.60.0

- Add ecological causal tier governance (`cast_tiers()`) classifying predictors
  into exogenous drivers (Tier 1), climate-mediated habitat/soil covariates
  (Tier 2), and sampling/spectral proxies (Tier 3) without manual DAGs.
- Add paired overcontrol-bias diagnosis (`cast_overcontrol()`) comparing
  exogenous Total-Effect SDMs against mediated Tier 1 + Tier 2 SDMs across
  spatial CV and counterfactual climate projections.
- Add Spatial Block Cross-Fitted Double/Debiased Machine Learning (`cast_dml()`,
  `predict.cast_dml()`, `cast_dml_raster()`) computing orthogonal nuisance
  residuals via `ranger`, Robinson Spatial ATE with spatial cluster-robust
  standard errors, and varying-coefficient R-Learner Spatial CATE maps via
  `mgcv::bam` with bidirectional Mahalanobis positivity masking.
- Add baseline-to-future environmental correlation breakdown diagnostics
  (`cast_collinearity_shift()`).

# castSDM 0.50.0

- Focus the package API and documentation around counterfactual spatial effect
  maps (`cast_effect_map()`, `cast_attribution()`, `cast_compare()`,
  `cast_plot_effect_map()`) paired with empirical support/positivity overlap
  and within-model cross-algorithm agreement.
- Add general-purpose preference-ordered collinearity screening (`"collinear"`
  and `"collinear_bic"`, Dormann et al. 2013; Benito 2024) with optional
  generic `preference_order`, dropping zero-signal noise and eliminating
  high-dimensional GAM concurvity and proxy dilution without species presets.
- Remove dataset-specific predictor regexes (CSDLv2/Hydro90m/GLU/HLU) and fix
  `basemap = "world"` to auto-zoom to any study extent on Earth.
- Speed up end-to-end runtime without altering scientific methods: automatic
  multi-core PSOCK parallel spatial CV, `FLT4S` + `ZSTD` tiled GeoTIFF output
  with fast header verification, empty-block cache skipping, and fast file
  metadata fingerprinting.
- Fix `cast_select()` sequential preference-ordered correlation and
  cumulative VIF admission so lower-preference proxy swarms cannot evict
  top-preference climate drivers.
- Distinguish regularized Mahalanobis multivariate positivity (`Positivity
  caution` / `Training support`) from kNN-DI AOA (`cast_predict(..., aoa =
  TRUE)`), fix unused discrete legend swatches, add unified
  `config/predictor_pool.csv` support (`include` / `policy_reason`), and speed
  up core figure exports and baseline positivity caching losslessly.
- Streamline public exports by keeping internal S3 constructors and secondary
  wrappers non-exported.

# castSDM 0.49.0.9000

- Workflows and Shiny can read a user-declared layer manifest and study mask.
- Add an optional training-only binomial BIC screen. Preserve logical
  environmental variables during VIF screening.
- Validate workflow settings before a run and keep presentation scripts out of
  the case input identity.

# castSDM 0.49.0

- Reuse identical numeric inputs within fitted additive GAM terms for current
  and future prediction blocks. The fitted bases, coefficients, predictor
  values and native grid are retained.
- Read only relevant native raster windows when checking common scenario
  coverage and training quantile envelopes.
- Bound random forest prediction workspace using the fitted tree count.
  Every tree and prediction row is retained.

# castSDM 0.48.2

- Keep Shiny point queries and spatial refit evidence tied to the displayed
  result, including when a saved scenario map is reused after point analysis.
- Extract unchanged scenario predictors once per location. Point-only requests
  skip map preview and colour-scale computation and retain verified map links.

# castSDM 0.48.1

- Reuse verified environmental blocks independently of fitted predictions.
  On-demand response maps adopt a compatible cached layout within memory limits.
- Check the recorded analysis mask before exploring a completed case and avoid
  reusing masked predictor blocks for a different analysis domain.
- Share environmental fingerprints within each exploration request.

# castSDM 0.48.0

- Reuse fitted GAM bases directly for changing smooths in paired comparisons.
  Fitting, current predictions and climate inputs keep the same definitions.
- Keep GBIF rows with missing identifiers eligible for location-based duplicate
  checks and treat missing declared taxon labels as unverified.

# castSDM 0.47.1

- Report a distance-only hold-out AUC and nearest-training-presence distances
  to show how much separation geography alone gives the sampled test labels.

# castSDM 0.47.0

- Resolve workflow inputs from the project settings, without taxon-specific
  paths, masking rules or metadata assignments.
- Derive automatic physical blocks from point geometry and class counts.
  Explicit blockCV designs remain supported.
- Sample unique background cells without replacement, including singleton pools
  and bias rasters. The workflow derives its default budget from eligible data.
- Use reported sampling dates for temporal matching and keep source years visible.

# castSDM 0.46.0

- Preview the real spatial validation design before fitting or projecting. The
  report includes geographic separation, class counts and marginal coverage.
- Accept a declared predictor CSV and an optional comparable survey background.
  Qualify candidate variables before sampling and retain fold-local VIF.
- Allocate projection threads across active scenario workers. The example can
  use a separate raster-stage core budget without changing fitting threads.

# castSDM 0.45.1

- Write large current-predictor cache blocks with faster lossless gzip while
  retaining existing scientific cache keys and integrity checks.
- Highlight the smallest training presence count and the number of spatial
  test folds that can estimate discrimination. Report both environmental
  coverage criteria in the example workflow and mark optional maps on demand.

# castSDM 0.45.0

- Report failed spatial designs with the original blockCV error, the attempted
  scale and the available block count. Outer hold-out and inner CV can use
  separately declared scales.
- Bind completed case outputs to input fingerprints. Shiny and replotting
  share the same completion check. Record pending scenario ownership before
  dispatch so a run can safely recover an interrupted publication.
- Reuse exact coverage counts per layer and avoid repeatedly clamping identical
  scenario columns. Record prediction timing by engine.
- Calculate individual environmental response maps on request in the example
  workflow. Model validation and the paired scenario maps still export directly.

# castSDM 0.44.1

- Verify the written raster before publication, checking every band and valid-cell
  counts. Recheck verified-input legacy scenarios before reuse and rebuild only
  corrupt outputs in the same patch-release workspace.
- Eliminate repeated static-predictor coverage checks. Keep the same cells,
  fitted models and numerical response definitions.
- Report direction agreement among spatial fits retaining a driver separately
  from its selection frequency. Default figures focus on validation, paired
  suitability, driver response and range/disagreement; supplementary work is
  available on demand.

# castSDM 0.44.0

- Share one current-block cache contract between scenario projection and
  environmental response maps. Verify the prediction receipt against the
  scenario's saved key, including after another run overwrites an output.
- Stabilise package-generated GAM formula environments and model identities
  without dropping model coefficients, basis information or input checks.
- Parallelise independent current-prediction blocks within the existing
  worker/memory budget, reuse the worker pool for scenarios and write native
  predictions in their original order. Regular GAM prediction is unchanged.
- Distinguish the central marginal-quantile envelope from the full observed
  training range in scenario and spatial-fit diagnostics. Report presence
  and background counts for common explanation locations, without claiming
  confidence or ecological causal identification.
- Separate numerical response preparation from figure export in the example
  workflow. `cast_figures(prepare_only = TRUE)` saves products/source tables;
  `render_only = TRUE` exports them without repeating predictions.
- All model/selection defaults remain general. No species-specific parameter
  search, predictor quota, spatial-design adjustment or fabricated data is used.

# castSDM 0.43.0

- Inspect and save all spatial fold designs before fitting, including actual
  block scales, buffered training counts and per-metric class availability.
  Reuse the declared designs without changing their scale or fold count.
- Predict single-class test folds; retain Brier/log loss and report undefined
  discrimination metrics as NA with explicit valid fold counts. Single-class
  training folds fail preflight. Incomplete OOF predictions retain diagnostics
  and cannot supply thresholds, evaluation or publication projections.
- Checkpoint completed CV folds with input, design, code and dependency
  verification. Interrupted runs reuse valid compact fold products; failed
  folds are diagnosed and retried. Save GAM concurvity with the initial fit.
- Reuse exact raster coverage counts across matching masks and source files.
  Report predictor coverage at occurrence locations and reuse extraction QC;
  preserve observations and the declared missing-data policy.
- Accept explicit aligned custom study masks in scripts and Shiny. Study
  regions, background designs and model settings remain user declarations;
  no taxon-specific optimisation or automatic ecological scope is introduced.

# castSDM 0.42.0

- Require an explicit taxon when creating a workspace. Script and Shiny entries
  now resolve the same persisted project selection; remove silent fish defaults
  and reject conflicting session overrides before reading the environmental pool.
- Keep input format and analysis domain independent of the taxon name. Report
  the selected species, occurrence file, domain, effective numerical settings
  and species-specific training cache before inventory/preparation.
- Namespace workflow training caches by species as well as input/code hashes;
  add the taxon identifier to preparation fingerprints. The raw environmental
  inventory remains reusable across species; occurrence/background preparations,
  selections, fits and validation are not shared by species name alone.
- Include the declared coordinate CRS in CV cache identity and use the same
  complete inputs for its receipt. Attach the current selection audit to reused
  numerical fits instead of retaining earlier screen metadata.
- Expose thinning distance and actual-domain predictor coverage in workflow
  settings and the Shiny setup form. Retain the simple VIF/model protocol and
  data-driven selected predictor counts; do not alter ecological observations.

# castSDM 0.41.0

- Check explanation sensitivity using the existing spatial training fits at
  fixed external locations and actual future covariates, including predictors
  selected only within folds. Save per-model contrasts and common-support
  summaries, zero responses and selection counts; add no extra learner or fits.
- Reuse verified publication response rasters in Shiny, including table-only
  requests. Separate native common-support grid means from CV-location means;
  show spatial-refit sensitivity and saved per-model change maps.
- Aggregate valid native cells for interactive previews instead of regular-cell
  subsampling; apply support masks before aggregation and distinguish mixed
  support explicitly. Use a shared observed case magnitude scale;
  retain saved maps while a table request finishes. No native values are clipped.
- Prepare only requested figure bands and focus-driver previews. Core exports
  no longer compute unused range classifications or complete driver atlases.
  All previous atlas options and cartography remain available explicitly.
- Read sparse native cell windows in their original order, and open coverage
  sources once for sequential bounded reads. Preserve all observations and
  scientific raster values; reject incomplete OOF threshold calibration rather
  than substituting 0.5.
- Allocate whole hold-out blocks toward each response class fraction rather
  than total rows alone. Report both class counts, achieved fractions and
  mathematically unattainable targets when a single block dominates a class.
  Do not split blocks or select partitions using predictive performance.
- Use the same GLU inventory in the supplied fish and squirrel presets. Treat
  the projected squirrel file as supplied records with unverified provenance,
  not automatically as audited GBIF data. Retain a frozen validation cohort and
  report excluded records complete on the final predictors without adding them
  after evaluating the hold-out. New runs use cast041_chelsa_ensmean.

# castSDM 0.40.0

- Apply one raw-input training-range clamp across response curves, ordinary
  engines, scenario contrasts and tiled prediction. Fix GAM response-cache
  clamping and prevent MaxEnt-only feature clamping. Preserve native offsets.
- Reuse the paired scenario kernel in shift effects. Shifts now require an
  explicit value; multiple drivers require named changes in declared units.
  Missing model predictions cannot silently change an effect's ensemble.
- Scope fit-identity reuse to one operation, detect changed fit values, and
  invalidate numerical caches from code dependencies rather than package version.
  Remove the obsolete release-specific cache-compatibility list.
- Retain every saved CV location in exploration by default and label the
  ranking population. Remove the interface's hidden 5,000-location limit.
  Show the complete fold-frequency distribution, including zero selections
  in current CV runs, rather than only the most frequent variables.
- Keep VIF and the ecological analysis domain; report predictor source/scale
  context, GAM substitutability and native map coverage explicitly.
- Replace simulated tests with portable regressions using all 11,817 actual
  Schizothoracinae presence/background rows and actual CHELSA future values.
  CI now executes tests. Add full saved-case prediction parity and timings.
- Derive one workflow run ID for the scripts and interface. New runs use
  cast040_chelsa_ensmean; existing results remain in their original directories.

# castSDM 0.39.0

- Focus the default figure collection on eight main validation, scenario and
  environmental-response figures. Compute ALE only for fitted predictors that
  actually change in the supplied scenarios. Fixed profiles, complete response
  atlases, MESS and supplementary diagnostics remain explicitly requestable.
- Prepare requested numerical products once, then render exports once. Remove
  recursive figure phases and avoid revisiting unrelated products; time numerical
  preparation and export separately. Preserve all native scientific products,
  full-data fitting, spatial validation, map style and complete export options.
- Remove the hidden 2,000-row ALE/PDP reference cap. Reuse exact additive GAM
  term values while retaining ordinary prediction for unsupported formulas.
  Record the full reference count and verify against published iml ALE on real
  saved reference data. No ecological measurements or labels are manufactured.
- Add real-case conditional response sensitivity across saved training and full
  refits on every original hold-out location, with one paired support denominator.
  This diagnostic neither refits models nor identifies ecological causal effects.
- Start the maintained example in cast039_chelsa_ensmean. This release does not
  introduce another selector, estimator, dependency or causal-identification claim.

# castSDM 0.38.2

- Fix lost supported-response footprints: mask effects on the native grid,
  then average valid portions into display cells. Main response maps use the
  identical common support as their means; E_ diagnostics retain each driver's
  both-background support. Preserve full-domain D_ maps and native rasters.
- Audit full, common-supported and per-driver supported display footprints
  separately. Mark coarse support cells as outside, inside or mixed instead of
  masking valid native effects with conservative coarse minimum flags.
- Reuse geometry-only display templates, common-domain current projections,
  footprint audits and colour-limit statistics within figure export. Project
  only driver bands actually drawn. Keep the original map style and all figures.
- Add opt-in real-case display/cache regression. Start a fresh
  cast0382_chelsa_ensmean example; VIF, fitted models, thresholds and the
  river/locality domain remain unchanged.

# castSDM 0.38.1

- Fix workflow temporal matching after audited source dates are restored.
  Return the reference year and its provenance as separate fields, normalise
  the numeric scalar at the matcher boundary and construct an explicitly
  aligned reference-year column. Preserve all scientific selection rules.
- Record temporal_matching as its own timed workflow stage. Add a real-data
  regression spanning reference-year derivation, 335-layer metadata matching
  and output-table serialization, including legacy attributed-year input.
- Start the maintained example in cast0381_chelsa_ensmean to avoid mixing a
  failed 0.38.0 claim with the repaired implementation.

# castSDM 0.38.0

- Preserve the declared river/locality analysis domain. Report native prediction
  coverage against both that domain and the national mask; blank map context is
  unpredicted, and grid-cell coverage is not aquatic surface area.
- Coarsen display-only rasters with overlapping valid-cell averages, categorical
  modes, conservative minimum support flags and maximum novelty flags. Replace
  sparse-footprint bilinear/nearest displays. Record native-centre representation
  in display_coverage.csv without changing native predictions or thresholds.
- Restore original SchiSOFT metadata when supplied alongside converted records.
  Match source IDs, species names and coordinates before joining; restore source
  genus/rank and retain the dataset subfamily separately. Retain original
  dates, intervals and substitute-date remarks; use only unambiguous reported sampling
  years for a training-side temporal reference (single dates or within-year intervals). Record possible coarse-coordinate
  flags without treating them as proven uncertainty or moving/deleting points.
- Add common_summary with the same marginal paired support across all driver
  contrasts. Use it in the main environmental-response panel; preserve full-domain
  summaries and every D_ atlas. Clarify cache reuse and river-locality scope in
  logs and Shiny. Keep VIF, engines and the regular-GAM prediction policy.

# castSDM 0.37.0

- Qualify the documented N-SDM GLU global-anchor patch approximations out of
  the case input pool. Preserve other eligible landscape predictors, record
  the reason and source, and never impute undefined patch metrics. This is
  case-library qualification, not a new generic selection rule. Keep VIF <= 10
  without a predictor-count target. Start a fresh cast037_chelsa_ensmean case.
- Calculate regular GAM current contributions once per verified raster batch
  and share compact contributions across futures and response maps. Keep the
  regular, batch-invariant prediction policy and direct-prediction fallback.
- Export unweighted per-model paired response summaries alongside frozen
  ensemble weights, including signed/absolute means and supported-domain means.
  Reuse existing predictions; retain summary increments in resumable batches.
  Expose sampled member responses in the Shiny response panel and bundle.
- Draw shared current-member and common-support atlas maps once instead of
  repeating them under future labels. Preserve all distinct future maps,
  predictor response pages, original cartography, PNG/PDF and native rasters.

# castSDM 0.36.0

- Retain discrete BAM fitting but use regular prediction everywhere. Predictions
  no longer depend on raster batch size; supported additive GAM/BAM contrasts
  reuse exact term contributions. Evaluation and projection caches invalidate.
- Reuse verified current raster blocks and matching per-model paired predictions
  in environmental response maps. MESS prepares its empirical reference once,
  reuses unchanged factors and avoids repeated current-source extraction.
- Preserve every fitted-predictor response in paginated R_ atlases (12 panels per
  page); main response panels show scenario-changing factors when available.
  Keep the existing cartography and PNG/PDF exports. Failed fixed-profile
  predictions raise an explicit error instead of silently producing NA curves.
- Record workflow and figure-phase elapsed times plus the one-time current-block
  preparation cost. Report temporal slice decisions, unavailable earlier slices,
  predictor-category counts and overlapping occurrence missingness.
- Start the single-species case in cast036_chelsa_ensmean. Do not combine 0.35
  approximate GAM predictions, OOF thresholds or comparison outputs with 0.36.
  VIF <= 10, engine-fitting policies and complete figure availability remain.

# castSDM 0.35.0

- Cache observed, finite current cells once per raster block; baseline, domain
  checks and all futures reuse them. Keep numerical contrasts, native scores,
  thresholds and model-fitting policies unchanged.
- Retry a failed file-backed block once through a fresh source handle. Persistent
  failures report scenario/phase, rows, variables, paths and captured warnings.
  Never fill failed reads with NA or silently omit a failed scenario.
- Return structured worker failures, preserve completed results, publish
  scenario_status.csv and per-scenario progress/failure records, and start workers
  only for pending tasks. An incomplete comparison cannot produce a completion marker.
- Store checksummed serialized cache bytes and use encoding-header-independent
  identity serialization. Old cache formats are intentionally invalidated; use
  the new cast035_chelsa_ensmean directory for a fresh scientific run.
- Separate changing-factor and static-background marginal range support. Report
  saved-GAM concurvity and effective degrees of freedom without refitting, and
  expose interpretation limits in Shiny. Actual-scenario explanations default
  to the genuinely changing factors; explicit hypothetical shifts remain available.

# castSDM 0.34.0

- Replace the default elastic-net selector with iterative training-fold VIF;
  retire the penalty-search implementation and its inner-fold settings. No
  predictor-count target or protected climate slot is introduced. Reuse the
  correlation matrix for conventional VIF computation and record elimination.
- Add per-indicator missingness audit and an explicit strict option retaining
  sampled sites while excluding incomplete predictors before splitting. Keep
  complete-case QC as the default; neither policy imputes measurements.
  Record per-predictor missing counts and the conditional validation scope.
- Use standard linear/quadratic MaxEnt features in the case workflow to avoid
  automatic product/hinge expansion across the larger VIF-retained set.
- Reuse proven identical file/band layers in raster attribution rather than
  reading static predictors twice; verify against full-reading real outputs.
- Skip per-factor raster attribution when no fitted scenario driver changes;
  label that condition in maps and Shiny instead of implying ecological stability.
- Fix empty CV warnings and stale unavailable-product tables. Paginate full
  selection and fold-inclusion catalogues while keeping the overview readable.
- Expose VIF and missingness policies in Shiny, with observed training ranges
  beside explicit hypothetical shifts. Keep climate-only CHELSA scenarios,
  original map layouts and complete PNG/PDF export capability.

# castSDM 0.33.0

- Focus the explanation interface on environmental response maps with explicit
  current/future-background consistency, support and engine disagreement.
  Export per-driver consistency maps and counts; preserve the existing figures.
  Scenario factor selection now selects explanations of the complete imported
  scenario, rather than silently freezing the remaining scenario changes.
  Optional descriptive grouping is off by default.
- Correct semantic qualification of continuous distances/elevations ending in
  basin. Index available numeric layers separately from study-mask coverage.
  Check coverage on the actual analysis mask, retaining missing values.
  Observed nonclimate predictors have a declared fixed-current projection policy.
- Use native minimum-distance river grid cells intersected with the locality
  scope. Observation coordinates are never relocated. Grid counts/area do not
  represent the wetted area of rivers. New scientific settings use a fresh
  cast033_chelsa_ensmean analysis directory.
- Set an explicit case background budget (10,000 by default), exposed in Shiny;
  report ratio limits only when requested. Add an opt-in actual-data background
  sensitivity check with fixed predictors, evaluation rows and spatial folds.
- Reuse verified shared static raster bands and repeated environmental prediction
  combinations; preserve exact prediction row subsets for discrete BAM.
  Reuse shared atlas panels with bounded in-memory caching and print cache hits.
- Retain empty changing groups as explicit fitted-model non-response; no
  predictor is forced into selection. Identical fitted scenario inputs share
  verified artifacts and are not predicted repeatedly.
- Record fold/engine times, generated MaxEnt feature counts and attributed
  fitting warnings. Preserve elastic-net screening and published ALE.

# castSDM 0.32.0

- Pass the actual coordinate CRS through hold-out, screening and outer spatial
  CV. Use calibrated physical blocks for hold-out; preserve block geometry and
  draw its boundaries. Stop on failed designs rather than changing the nested
  validation strategy implicitly.
- Use native engine scores by default. The previous weighted training-mean
  shift remains explicit opt-in and is not described as probability calibration.
- Add the mature threaded bam/discrete fREML GAM backend, with the previous gam
  backend retained. Record per-engine fit time and backend. New fitting and
  validation policies require a fresh cast032_chelsa_ensmean analysis.
- Reuse additive GAM terms including ordinary numeric/binary linear terms;
  evaluate only changed future terms. Dispatch scenarios one per worker task.
- Export existing diagnostics/maps before expensive explanation products.
  Figure presets compute only required products and retain the complete
  cartography/export collection. Published iml ALE is the default response
  curve; original PDP remains available explicitly.
- Checkpoint actual attribution raster batches and resume without repeating
  completed predictions. Show finite-cell counts and elapsed time. Use the
  existing 1e-12 score tolerance consistently for response-direction diagnostics.
- Validate on saved actual models, actual native-grid crops, actual spatial
  rows and real-file preflight; no full research workflow is executed.

# castSDM 0.31.0

- Replace the capped selector with binomial elastic net on linear/quadratic
  terms. Select regularisation by inner spatial fold log loss and the one-SE
  rule; repeat screening within each outer training fold. Remove fixed/adaptive
  count targets, category quotas, univariate ranks and coefficient truncation.
- Qualify predictor semantics before screening: exclude identifiers and
  unencoded nominal/cyclic codes; retain varying binary/ordinal measurements.
  Remove unit-dependent variance cutoffs. Save qualification, spatial losses,
  the penalty path and actual fold design; accept a null selection honestly.
- Stop rather than silently replacing an invalid spatial hold-out with a
  random split. Record effective blockCV/grid designs, including the extent-grid
  default when a physical autocorrelation range cannot be estimated, and GAM fallback formula/
  reason; reject unconverged GAM fits. Standalone VIF uses observed predictors
  directly and no count floor; remove its unused car dependency.
- Use a fresh cast031_chelsa_ensmean workflow directory, preserving old results.
  Do not force climate variables when data-driven screening selects none.
  Keep the established publication cartography and climate-only future recipe.

# castSDM 0.30.0

- Ship one installed CHELSA workflow and `cast_workflow()`. Shiny now provides
  data configuration, physical input checks and explicit full-analysis submission.
- Use CHELSA baseline 1981-2010 and delivered ensemble-mean SSP126/370/585
  climates for 2011-2040, 2041-2070 and 2071-2100. Hold all other predictors
  current. Save source units/definitions, exact mapping and ensemble limitations.
  Require a new analysis directory when replacing CNClim with CHELSA.
- Allow one changing predictor group in `cast_compare()`, exporting current,
  future, paired change, support, disagreement and each active engine's layers.
  Retain the two-group API; omit inapplicable factorial products in paired cases.
- Simplify Shiny, fold advanced settings, protect against duplicate jobs, allow
  cancellation, native-grid queries, complete case exports and view replay.
  Preserve formal maps and all available figure exports.
- Compute model agreement at changed supported sample locations. Keep legacy
  unconditional columns and report actual common-population denominators.

# castSDM 0.29.1

- Compare all driver responses on the same finite, range-supported saved
  locations. Report actual predictor changes separately from zero model
  response; unchanged scenario predictors are not ranked as drivers.
- Show current- and future-background responses together, with background
  sign reversals and model sign agreement. These diagnostics reuse existing
  per-model predictions and require no additional fitted-model calls.
- Automatically focus detailed maps on the unique largest scenario response;
  retain tied ranks and do not choose a winner when the first rank is tied.
  A selected driver exposes both background responses, sign agreement and
  context diagnostics without predicting every driver's national map.
- Export a GUI view state and executable replay script, including scenario,
  selected layer, map view and native-grid point/profile query. Original real
  case inputs remain required; replay never submits a research workflow.

# castSDM 0.29.0

- Add `cast_app()` for local browsing of completed real cases, native-grid
  point queries, scenario/explicit finite-change exploration, response groups,
  existing publication figures and reproducible exports. Long calculations
  run in a separate R process with the calling installation verified; opening
  the interface does not run the research workflow.
- Add `cast_explore()` using the existing paired attribution kernel. Real saved
  CV locations and recorded spatial folds support descriptive response grouping;
  native maps, bounded display previews and content-verified receipts are kept
  separately in `interactive/`, leaving fitted models and formal figures intact.
- Add `cast_response_groups()` with spatial-fold one-standard-error pruning,
  a valid one-group outcome, explicit rules and missing/unsupported row handling.
  These are finite-change model explanations following published FME/cAME ideas,
  not a new causal estimator, CATE or independent ecological validation.
- Allow total-only `cast_attribution(drivers = character())` and named raw-unit
  `shifts` applied inside processing blocks, avoiding a duplicate shifted raster
  stack. Existing no-shift prediction and cache contracts are retained.
- Add the single-species `05_SHINY.R` entry and retain the existing complete
  analysis/figure workflow. Unchanged 0.28.x studies can resume through the
  audited version adapter; scientific scripts and settings remain unchanged.
- Use real-case verification for this release. The lightweight CI package check
  does not execute the historical simulated examples, vignettes or test fixtures.

# castSDM 0.28.3

- Validate reporting-scenario driver maps through the attribution receipt,
  including models, predictor content, mask and settings. Remove the duplicate
  attribution-object cache that could reuse another scenario's driver maps.
  `resume = TRUE` can reuse a verified attribution with `overwrite = TRUE`;
  `resume = FALSE` forces recomputation.
- Report non-interpolated average precision (AP) in diagnostics and the printed
  evaluation summary. Its constant-score baseline is sampled prevalence. Keep
  historical trapezoidal PR-AUC values unchanged, document their different
  definition, and omit that area from the constant-baseline row. Add the sampled
  prevalence references to PR plots without changing the map layouts.
- Reuse figure exports only when numerical data, installed code, dependencies,
  display settings and file hashes match. Regenerate missing or damaged exports
  individually. Changes in evaluation data invalidate the diagnostic bundle;
  incidental session information does not invalidate numerical figure caches.
- Preserve the six training-stage and frozen-fit prediction identities. The
  single-species entry resumes unchanged 0.28.0-0.28.2 analyses with a maintenance
  receipt; preparation and diagnostic caches may refresh once after upgrading.
  The complete figure collection and scientific fitting policy are retained.

# castSDM 0.28.2

- Reject missing local file-backed comparison inputs before worker startup,
  hashing, prediction or output creation; recheck sources in scenario tasks
  and include the scenario name in worker failures.
- Support the CHECO26 `reg` layout and legacy `glo` inventories with stable
  predictor identifiers. Example preflight now validates physical files in
  both inventories, including in dry-run mode.
- Preserve the 0.28.0/0.28.1 numerical prediction and training cache contracts;
  these changes validate I/O and do not change model methods.

# castSDM 0.28.1

- Strip source/bytecode namespace references from serialized bootstrap closures,
  preventing a default-library copy from loading before worker library setup.
  Materialize namespace identities in each process and compare in the caller. Pin workers to
  the caller's installation and isolate startup profiles; genuine version,
  path, R-version and code mismatches still fail with precise diagnostics.
- Verify workers before expensive input hashing/current prediction/common
  domain scans, reuse the verified cluster, and record worker startup time.
- Preserve 0.28.0 scientific fingerprints and caches for this worker-only patch.
  The example can resume an otherwise identical 0.28.0 case with an audited
  maintenance record; scientific configuration/source changes remain guarded.

# castSDM 0.28.0

- Restore publication cartography for comparison plots, including the China
  provincial outline, dashline, South China Sea inset and established palettes.
  Dense gridded layers are embedded efficiently in PDF while text/borders stay
  vector; no generic terra preview replaces the cartographic figures.
  Transparent grid anchors preserve sparse-cell positions; PNG/PDF reuse one
  constructed layout. SVG and TIFF are optional export formats.
  Screening catalogues paginate every scored predictor; numerically
  underflowed zero p-values are retained at the machine-positive display floor.
  PDF export probes Cairo text support and falls back to standard PDF/Helvetica
  when unavailable; failed exports report the actual device error directly.
- Add `cast_figures()` with the full numbered 01-10 collection plus selection,
  threshold, weights, AOA and available contrast/SD/support/driver atlases.
  Export every available scenario/layer and write explicit inventory/status
  reasons for unavailable products, with per-figure source tables.
- Cache fixed/PDP curves, native-grid range classes, frozen-model driver maps,
  MESS and display grids separately from rendering. `render_only = TRUE` never
  predicts or refits. Original model/scenario rasters remain untouched.
- Reconnect the full collection to the single-species run/replot entries;
  default new runs use `cast028_*`. Side-by-side pure-R package installations
  protect existing running sessions. Capture script hashes at run entry.

# castSDM 0.27.1

- Fix cache validation when R retains package source references (including
  GitHub Actions). Canonical serialization ignores only `srcfile` metadata,
  while retaining actual calls, models, data and executable dependencies.
  Source-preserving installs now resume model stages across RDS roundtrips.
- Advance cache receipts to schema 2. Older caches are left intact and are
  recomputed under the corrected fingerprint rather than silently trusted.

# castSDM 0.27.0

- Add `cast_diagnose()` and automatic run diagnostics: frozen-ensemble hold-out
  evaluation even without maps, fold composition/AOA, selection frequencies,
  sampled-response baselines, reliability bins and metric definitions.
- Retain native and shifted OOF/hold-out scores from one engine prediction.
  Clarify that logit offsets fix weighted training mean scores, not ecological
  probability calibration. Never choose a new policy from hold-out labels.
- Correct protocol clamping: `cast_run()` now applies its declared clamp in
  fold testing and hold-out evaluation as well as maps. Standalone defaults
  remain unclamped. New validation may differ from historical results.
  Evaluation without any training/supplied threshold leaves binary metrics
  unassessed instead of optimizing them on hold-out labels.
- Add all-scenario common-support summaries, paired sign conflict/agreement
  and explicit denominators alongside scenario-specific support summaries.
- Count requested sensitivity thresholds inside prediction blocks; reuse
  saved counts, and use persistent tile-aligned reads for other thresholds.
  Extra diagnostic thresholds do not trigger prediction. Save phase timings.
- Reuse exactly unchanged corners per row, retain paired model contrasts and
  write band-interleaved tiled rasters. Add reproducible bounded benchmarks;
  they do not establish a whole-workflow speedup or predictive improvement.
- Update the single-species example to `cast027_*` outputs, automatic
  diagnostics, explicit taxon/year provenance, optional declared year QC and
  common map scales. Existing `cast026_*` scientific outputs are preserved.

# castSDM 0.26.0

- New `cast_compare()` constructs paired grouped scenarios with frozen model
  weights, common finite inputs, static-layer checks, support summaries and
  paired model SD. Tables and rasters share one contrast kernel.
- Interpretation is explicitly model-conditional. Legacy `*_main` fields are
  baseline simple effects; new `*_average` fields are averaged effects.
  Surface-SD diagnostics are labelled separately from paired model SD.
- Fix finite-domain and mask handling for continuous/binary factorial results,
  validate binary 0/1 inputs and consistently use `>=` thresholds. Sensitivity
  analysis reads saved predictions without refitting or new prediction.
- Fix AOA training dissimilarity to use the nearest other row: FNN already
  excludes self. AOA results from earlier versions must be recalculated.
- Add content-verified training-stage caches independent of output paths and
  futures, validated prepared splits, OS locks and atomic publication.
  Comparison and attribution receipts also verify output hashes.
- Share current predictions across futures, reuse exact additive GAM terms,
  skip empty masked blocks, stream raster centroids and bound RF threads under
  a total resource budget. No production runtime claim is made.
- Expose projected-metre thinning, protocol group coverage counts and hold-out
  block counts. The versioned single-species example now uses public package
  calls; driver attribution is optional and disabled by default.
- Replace placeholder vignettes with small executable workflows.

# castSDM 0.25.0

- `cast_select()` gains `ensure_n`, a named integer vector giving the minimum
  number of survivors retained from each `ensure` coverage group. The
  representatives are selected before the target cap and protected from it,
  so a static-rich pool cannot crowd the required climate/LULC drivers out of
  the model. `climate = 2L` reserves two climate slots for a factorial model.
- `ensure` now protects an already-selected group representative from the
  target cap as well as topping up a missing group.

# castSDM 0.24.0

- `cast_select(method = "screen")` diagnostics now record the elastic-net
  non-zero count, whether the `ncov` target cap was applied, how many variables
  the target cap removed, and the removed variable names. Those variables carry
  `selected_reason = "target_cap"` in `scores`, so the final variable count is
  auditable instead of being hidden behind the `maxncov` guardrail.
- The package retains the same fitting, projection and factorial APIs. The
  application workflow now uses one analysis domain for background sampling,
  projection and maps, and allows static predictors into the model while
  holding them fixed across scenarios; those are workflow contracts, not new
  package entry points.

# castSDM 0.23.1

- Map rendering now clips the basemap to the same analysis-domain polygon as
  the rasters, draws the domain as a dashed outline, and uses a 0.02 degree
  display grid. This removes the sharp raster/basemap edge without
  extrapolating predictions outside the analysis domain.

# castSDM 0.23.0

- New `cast_factorial_attribution()`: a 2 x 2 factorial causal scenario
  attribution for climate and land use. It computes climate and land-use main
  effects, the joint change, the interaction and the two conditional effects
  from four aligned current/climate-only/LULC-only/joint suitability surfaces.
  Continuous and binary range summaries, optional support and cross-model SD
  layers, a contrast GeoTIFF and an explicit claim contract are returned in a
  `cast_factorial` object.
- The factorial design fixes the other scenario component, so no DAG or
  adjustment set is required. The contrasts are model-based causal scenario
  attributions under stated assumptions, not identified real-world causal
  effects.
- `cast_attribution()` remains the within-scenario driver-only/retained
  decomposition; the two APIs answer different questions.
- Package title and description now foreground factorial causal scenario
  attribution while retaining the predictive engine and attribution contracts.
- `cast_ensemble_raster()` reports block progress at quartiles when
  `verbose = TRUE`, so long national projections are no longer silent between
  the grid message and the final raster.

# castSDM 0.22.2

- `cast_project_raster()` projection statistics now name centroid coordinates
  `*_centroid_x` / `*_centroid_y`, matching their projected CRS units instead
  of the misleading `lon` / `lat` labels.

# castSDM 0.22.1

- `cast_attribution()` now reports a `remainder` row in `summary` (total change
  minus the sum of driver-only effects), matching the existing `remainder`
  raster layer and documenting non-additivity explicitly.
- Attribution progress remains available through `verbose`; long-running
  callers should checkpoint driver subsets rather than relying on a single
  monolithic surface.

# castSDM 0.22.0

- `cast_attribution()` gains `clamp`; set it to `TRUE` to apply the same
  training-range clamp as `cast_project_raster()`.
- Projection statistics gain `n_current_present_total`, `n_unpaired_current`
  and `pct_turnover`; `pct_change` now uses the paired current range, matching
  the raster implementation.
- The screen message reports both the post-filter candidate count and the
  final elastic-net/ensure selection count.

# castSDM 0.21.0

- Variable selection: `method = "screen"` is an independent elastic-net
  screen implemented in the package (variance/unique-value filter, optional
  construct de-duplication, correlation pruning, `glmnet` ranking, and a
  `ncov`/`maxncov` cap). It also supports `keep` and `ensure` coverage. No
  external selection library is vendored.
- Engine set: RF, MaxEnt and GAM. The previous boosting engine is no longer
  available. GAM is fitted unweighted and calibrated with the same stored
  logit-scale prevalence offset as MaxEnt.
- `cast_select()` diagnostics record `final_ranks`, `coefficients`, `lambda`
  and `cap_binding`; forced predictors are never reported as
  collinear-thinned.

# castSDM 0.20.0

Breaking release: one production pipeline with an explicit evaluation protocol.

- Hold-out diagnostics (2026-10-20): `cast_prepare()` returns `split_type`
  (`spatial`, `stratified`, `random`) alongside the descriptive `split`
  string, so callers can distinguish a spatial hold-out from a fallback.

- Raster maintenance (2026-10-19): ensemble, single-shift maps, tiled prediction
  and paired attribution share row-block I/O and recoverable file publication.
  Full-grid output accumulators are removed. Mask geometry/read failures abort;
  masks now require one aligned layer and finite non-zero inclusion values.
- Tiled checkpoints fingerprint input content and callback dependencies, verify
  stored prediction digests and require matching completion receipts before
  skipping outputs. Prediction errors stop without publishing partial rasters.
  Predictor names `x`/`y` are preserved rather than mistaken for coordinates.
- Thinning puts unknown years last; a sole valid geographic record is sampled
  correctly. Recency alone is not evidence of coordinate precision.
- Effect maps are backed by streamed double-precision GeoTIFFs, including when
  no filename is supplied. Existing filenames require explicit overwrite.

- New `cast_protocol()` and `cast_run()` replace `cast()`. The protocol is the
  single declaration point for engines, selection, CV design, thresholds,
  prevalence calibration, ensemble policy and extrapolation handling.
  `cast_run()` echoes the effective values, and with `output_dir` writes
  per-stage artifacts with content-digest receipts into `manifest.rds`
  (stages/, tables/, odmap_report.md).
- Evaluation protocol: selection, thresholds and ensemble weights are
  estimated on the training split; the hold-out split is evaluated exactly
  once with pooled out-of-fold thresholds (`cast_evaluate(thresholds = )`);
  published predictions use the full-data refit; the ensemble threshold is
  optimised on the out-of-fold ensemble surface that is actually thresholded.
  Per-fold TSS/SEDI/kappa now use the pooled out-of-fold threshold instead of
  each fold's in-sample training cut, which had collapsed the held-out TSS of
  flexible learners (RF).
- AOA threshold follows Meyer & Pebesma (2021): 75th percentile + 1.5 x IQR of
  the pooled training-side nearest-neighbour DI; held-out DI and its share
  above the threshold are validation evidence (`share_outside_oof`).
- Prevalence calibration: with `prevalence_target`, every engine -- including
  MaxEnt, whose fit accepts no row weights -- is calibrated to the same
  training-sample prevalence through a stored logit-scale offset, so ensemble
  members share one scale. `cast_protocol()` defaults to 0.5.
- Spatial blocking: `block_method = "blockcv"` (default) builds square blocks
  with blockCV, sized from the spatial-autocorrelation range
  (`block_size` overrides); dependency-free `"grid"` fallback retained,
  `"env"` kept. `grid_random` and `cluster` removed.
- RNG hygiene: every stage seeds locally (`withr`) and restores the caller's
  RNG state; global `set.seed()` side effects removed; `ranger` prediction no
  longer advances the global RNG.
- Removed dead code: `cast()`, `cast_load_future_envs()`,
  `cast_save_future_projection()`, `grid_random`, `cluster` blocking.

# castSDM 0.19.0

- Accept external fitted models through `cast_as_fit()` with explicit prediction
  callbacks and training references; accept external `fold_ids` in `cast_cv()`.
- Preserve explicit RF mtry during tuning and refitting; forward engine settings
  through spatial CV and validate integer parameter ranges before fitting.
- Reject missing/one-class fitting responses and entirely nonfinite predictors;
  report imputation counts without claiming observed environmental support.
- Required pipeline CV/refit/ensemble stages now stop on failure. GAM smooth
  failures warn when a linear-only fallback is used.
- Reduce the maintained case report to four main figures; single-shift audits
  and ensemble permutation are explicit optional diagnostics. Add nearest-neighbour
  display resampling for binary/categorical maps. Retain `inst` assets and examples.
- Add paired current/future spatial attribution with frozen model weights,
  driver-only and retained-driver contrasts, range flags and model disagreement.
- Add source-native attribution plots and share cartographic rendering with
  the single-species workflow. Preserve all cartographic assets.
- Correct unavailable-CV label overlap and binary range legends; the case
  replot entry records original computation and revised plotting sources separately.
- Allow single-shift effects to use the same model weights as projection.
- Reframe the package around environmental drivers of habitat change.
- Allow independent future raster scenarios to use the caller's future plan,
  with explicit raster transport and a per-worker memory budget. Reuse exactly
  equivalent driver comparisons when only one predictor changes.
- Uniform background sampling now proposes mask cells without replacement and
  accepts only complete finite environments, avoiding a full multi-layer scan.
  The design is unchanged but seeded sample sequences differ from earlier versions.
- Single-shift maps evaluate only rows retained by their existing hard range
  mask, avoiding predictions that would immediately be discarded.

# castSDM 0.18.0 (unreleased)

## Fixed

### Silent-wrong-result class (the audit's highest-severity findings)

* `cast_cv()` no longer swallows a per-fold prediction failure. A model that
  failed to predict in a fold produced an all-`NA` vector with **no warning**,
  and that surface flowed into the out-of-fold predictions and thence into the
  ensemble threshold — a model that never predicted looked like a model that
  predicted poorly. Prediction, training-set prediction and threshold
  calibration failures inside a fold now each warn with the fold index, the
  engine name and the underlying message.
* `cast_cv()` gained a **fold-coverage floor** on the threshold guard. The old
  guard only checked that at least 10 out-of-fold values existed in total, so a
  surface that was complete *within the folds that worked* but missing every
  fold where the model failed still produced a "valid" threshold. At least 80%
  of folds (never fewer than 2) must now produce predictions; otherwise a
  warning names the shortfall. The per-model count is returned as
  `cv$pred_folds`.
* `cast_ensemble()` applies the same coverage test before thresholding the
  ensemble mean, and falls back to the weighted mean of per-model thresholds
  (with a warning) instead of deriving an operating point from a partial
  surface.
* `cast_ensemble_importance()` now records which models fail to predict, and
  **refuses to score** when a model fails on the unpermuted baseline. It used
  to let `.ensemble_rowmean()` silently reallocate that model's weight, so a
  "4-model ensemble" was scored on 3 models and still reported as 4.
  Permutations are additionally restricted to the same model set as the
  baseline so the comparison keeps a fixed denominator.

### Correctness and robustness

* `cast_predict_tiled()` re-read the entire predictor stack from disk once per
  model, because the model loop wrapped the tile loop. The loops are now
  ordered tile-outer / model-inner, so each tile is read exactly once
  (~4x less I/O for a four-model ensemble) while still holding one tile at a
  time in memory.
* `cast_predict_tiled()` no longer writes an all-`NA` prototype GeoTIFF before
  the sweep. An interrupted run used to leave that prototype behind, and the
  next `overwrite = FALSE` run would report "exists; skipping" and hand back a
  raster of pure `NA`.
* Raster output is staged in a temporary sibling file before publication
  (`.cast_write_raster_atomic()`) across `cast_predict_tiled()`,
  `cast_ensemble_raster()`, `cast_effect_map()`, `cast_project()` and
  `cast_project_raster()`. Resume logic keys off `file.exists()`, which
  previously meant a half-written GeoTIFF was accepted as complete. Rename
  is the normal publication path; the copy fallback is not atomic, so this
  is not a guarantee for every filesystem or interruption condition.
* `cast_fit()` and `cast_evaluate()` now reject a non-`data.frame` input.
  `cast_evaluate(fit, NULL)` used to pass validation silently (`NULL[["x"]]`
  is `NULL`, `all(logical(0) %in% c(0, 1))` is `TRUE`) and return all-`NA`
  metrics as though the evaluation had merely been inconclusive.
* `drivers = character(0)` and `models = character(0)` no longer silently
  expand to "every fitted predictor"/"every model". These used to be rewritten
  by the package's own `%||%`, whose zero-length-is-absent rule made the
  subsequent "must be non-empty" check unreachable. Both now use `is.null()`,
  so an explicit empty vector is reported as the error it is.

### Argument validation

Documented ranges that were not enforced at runtime now abort instead of
producing a wrong or empty result:

* `train_fraction` in `cast()` / `cast_prepare()` must lie in the open
  interval (0, 1). `0` built an empty training set and the whole pipeline ran
  on it; `1` produced all-`NA` evaluation metrics.
* `buffer` in `cast_cv()` must be finite. `Inf` passed the non-negative test
  and then excluded every training row.
* `tile_size` in `cast_predict_tiled()`, `buffer_km` / `min_cells` in
  `cast_study_area()`, `n_blocks` in `cast_prepare()`, `threshold` in
  `cast_vif()`, `num_threads` in `cast_fit()`, and `prefix` / `fig_dpi` /
  `min_score` / `min_metric_folds` in `cast_save_future_projection()`.

### Filename safety

Scenario names and output prefixes are pasted into output filenames. A
scenario named `../../etc/cron.d/x` escaped the output directory. Both are now
sanitised by `.cast_safe_name()` in `cast_project()`, `cast_project_raster()`,
`cast_ensemble_raster()` and `cast_save_future_projection()`, with a warning
naming every scenario that was changed and an error on post-sanitisation
collisions.

## Performance

* The cross-model SD and the `method = "median"` combination were computed with
  `apply(mat, 1, <closure>)` — one R-level callback per cell. At product scale
  (~3e7 cells) that is tens of millions of interpreted calls, which dominated
  the cost of the ensemble itself. Both are now vectorised
  (`.row_sd_finite()`, `.ensemble_rowmedian()`), using `matrixStats` when
  available. Measured on a 2e6 x 4 block: **0.27 s versus 19.1 s (71x)**,
  with values identical to the previous implementation.
* `matrixStats` is a new (optional) Suggests dependency; the package falls back
  to the original `apply()` form when it is absent, so results are unchanged
  either way.

## Internal structure

* `R/engines.R` (new) holds a learner registry: engine key -> backing package,
  label, plot colour, and the mapping from `tune$best` fields to the
  `cast_fit()` formals. Adding a fifth learner previously required edits in
  **four files and eleven dispatch sites**; a forgotten site silently produced
  an `NA` model or an invisible plot colour rather than an error.
* `R/ensemble.R` (1399 lines) was split into `ensemble.R` (core: scoring,
  weights, thresholds, aggregation, grouped and permutation entry points) and
  `ensemble-raster.R` (block engine and GeoTIFF output). The raster half is now
  the only ensemble module performing low-level `terra` I/O.
* TSS had three independent implementations that had already drifted in their
  NA handling; they now share `.cast_tss()`. The two AUC implementations are
  deliberately kept separate — `compute_auc()` serves the selector's inner
  loop and `pROC` serves evaluation's documented `direction = "<"` fix — but
  are now verified equal and documented as such.
* `cast_ensemble_by()`'s example referenced a `"glm"` engine that does not
  exist; corrected to the four supported engines.

## Infrastructure

* GitHub Actions are pinned to commit SHAs instead of floating tags (a tag can
  be re-pointed upstream). `permissions: read-all` was already in place.
* Version floors added for `cli (>= 3.6.0)`, `ggplot2 (>= 3.4.0)`,
  `sf (>= 1.0.0)` and `terra (>= 1.7.0)`, whose APIs this package depends on.

## Fixed (previous release notes retained below)

* `cast_ensemble()` / `cast_ensemble_raster()` no longer mislabel a
  weighted-min_score fallback as a deliberate fit. The fallback branch used
  `fallback_used <<- TRUE` inside the `switch()` block, which skips the
  function's local frame in R and stored the flags in the enclosing
  environment instead: the weights were correct, but `weights_fallback`
  stayed `FALSE` and `fallback_reason` stayed `NULL`, hiding the fact that
  the ensemble had collapsed to a single model (found in a production case
  where all four engine composite scores were negative and only GAM was
  silently retained). Plain assignment now records the fallback and the
  `cli_warn` emitted at fallback time is unchanged.

## AOA applicability, grouped/decay ensembles, ensemble permutation importance, kappa/omission/MPA metrics, environmental blocking (A2 deep-review round)

* **Area of Applicability (AOA; Meyer & Pebesma 2021)**: `cast_cv()` gains
  `aoa = TRUE`, which calibrates the dissimilarity-index (DI) threshold from
  the pooled held-out-fold DI values (95th percentile) in the standardized
  predictor space (model-independent, uniform weights; requires `FNN`).
  The calibration is stored in the `aoa` component of the `cast_cv` object
  together with the per-row held-out DI (`di_oof`).
* `cast_predict()` gains `cv`, `aoa` and `vi`: with `aoa = TRUE` each
  prediction row is flagged against the calibrated threshold (`aoa` logical
  column) and receives its raw dissimilarity index (`aoa_di`). The DI is
  computed on the unclamped input (clamping never softens the flag, same
  convention as MESS). Optional `vi` weights the standardized dimensions;
  a warning is issued when the supplied `cv` threshold was calibrated
  uniform.
* `cast_ensemble_raster()` gains `aoa_cv`: writes `<prefix>_aoa.tif`
  (flag) and `<prefix>_aoa_di.tif` (raw DI) block by block, on the
  unclamped block input.
* **Score-power ensemble weighting**: `cast_ensemble()` and
  `cast_ensemble_raster()` gain `decay` (default 1). With
  `method = "weighted"`, weights become `score^decay` (negative scores
  clamped at 0) renormalised; `decay = 0` degenerates to equal weights and
  `decay > 1` sharpens towards the best-scoring models. Raw scores are
  still reported in `model_scores` and `min_score` filters on the raw
  scores. The used exponent is stored in the `decay` field of the
  `cast_ensemble` object.
* `cast_ensemble_by()`: builds one ensemble per caller-specified group of
  models (the explicit castSDM analogue of biomod2's `em.by` grouping),
  returning a `cast_ensemble_grouped` object whose `predictions` carry
  `hss_<group>`, `hss_sd_<group>` and `binary_<group>` columns; groups may
  overlap. Print method included.
* `cast_ensemble_importance()`: permutation importance on the ensemble
  layer - each predictor is permuted `n_perm` times (default 25), the
  ensemble is recomputed with frozen per-model weights, and importance is
  `1 - cor(original, permuted)` averaged over permutations (Pearson or
  Spearman). Returns a `cast_ensemble_importance` object sorted descending.
* **Threshold-free evaluation metrics**: `evaluate_model_full()` and the
  whole CV chain (`cast_cv()` fold metrics, `cast_evaluate()`) now also
  report `kappa` (Cohen's kappa at the fold threshold, paired with TSS),
  and the threshold-free `omission_5` / `omission_10` (proportion of
  presence records below the 1-E quantile of all predictions; E = 5% / 10%)
  and `mpa` (maximum predicted area at 90% training sensitivity; Pearson
  2007-style). Aggregated columns `*_mean`/`*_sd`/`*_n_folds` follow the
  existing convention.
* **Environmental blocking**: `block_method = "env"` in `cast_cv()` and
  `cast_prepare()` - k-means partitions the scaled numeric predictor
  matrix (medians imputed, zero-variance columns dropped), so folds are
  contiguous in environmental space rather than geographic space
  (Roberts et al. 2017-style). Split labels distinguish
  `"environmental block (env)"` from spatial blocking.

# castSDM 0.17.0 (unreleased)

## Change-map coding, range-change statistics, binning and buffer units (P2 fast-win round)

* `cast_project()` and `cast_project_raster()` gain `coding`: change maps
  can be written with the package's internal encoding (`"cast"`: gain=1,
  loss=-1, stable_present=2, stable_absent=0) or with biomod2's
  `bm_RangeSize()` convention (`"biomod2"`: Gain=1, Loss=-2,
  Stable_Pres=-1, Stable_Abs=0) so saved GeoTIFFs feed
  BIOMOD_RangeSize visualisation scripts without remapping.
* Projection statistics gain `n_current_range` / `n_future_range` pixel
  counts and the biomod2-convention `pct_loss` (loss over the current
  range) and `pct_gain` (gain over the future range), in both
  `cast_project()` and `cast_project_raster()`.
* `cast_background(strategy = "environmental")` gains `bin_method`
  (`"pca2d"` PC1 x PC2 grid as before, or `"kmeans"` partitioning of the
  scaled environment space, the sdm convention) and `bin_k` (bin/cluster
  count, default 20).
* `cast_background(cell_thin = TRUE)` now warns when occurrences fall
  outside the raster or on NA-valued cells, reporting the lost share
  (previously they silently merged into the generic duplicate count).
* `cast_cv()` gains `buffer_unit`: the spatial exclusion band can be
  `"deg"` (planar degrees, as before) or `"km"` (great-circle Haversine
  kilometres). `"km"` requires decimal-degree coordinates and aborts on
  projected inputs.
* `print.cast_effect_table()` reports the masking rate (number of masked
  drivers and the lowest observed support) so the `min_support` default's
  effect on correlated drivers is visible.
* Documentation: the ensemble Score is described accurately as the mean of
  the finite components instead of a fixed /3 formula; the fixed 101-bin CBI
  is flagged as an internal diagnostic
  only, not comparable with ecospat-derived Boyce; `cast_vif()` documents
  the fewer-than-five-variables stopping guard.

# castSDM 0.16.0 (unreleased)

## Prevalence weighting, SRE/disk background, thinning, response curves, replication (P1 review round)

* `cast_fit()` gains `prevalence_target`: presence/background rows are
  weighted (weight = target/n per class) so the fitted prevalence equals the
  target, the standard presence-background correction. RF accepts the
  weights; GAM and MaxEnt are fitted unweighted and calibrated with a stored
  logit-scale offset.
  Evaluation metrics remain unweighted. `cast_cv()` and `cast()` pass the
  target into every fold and the full-data refit.
* `cast_background()` gains two sampling strategies (Barbet-Massin et al.
  2012): `strategy = "sre"` draws cells whose environments fall inside the
  per-variable presence quantile envelope (`sre_quantile`, default 0.025),
  and `strategy = "disk"` draws cells in a distance band (`disk_min` /
  `disk_max`, map units) around presences. Both restrict the NA top-up pool
  to the same design; an empty pool aborts with a hint instead of falling
  back to random.
* New `cast_thin()`: greedy great-circle (Haversine) thinning of occurrence
  records to a minimum distance (`min_dist_km`), with a seeded random
  visiting order for reproducibility; rows are returned in original order.
* New `cast_response_curves()`: single-variable response curves with the
  other predictors fixed at training medians or marginalized as partial
  dependence (`type = "pdp"`, Friedman 2001), plus optional two-variable
  interaction grids (`pair`); tidy long-format output with a ggplot-based
  `plot()` method for both layouts.
* `cast_background()` gains `n_rep`: independent pseudo-absence replicate
  sets, each drawn under its own sub-seed (a named `cast_background_reps`
  list; `n_rep = 1` keeps the plain data.frame return).
* `cast_cv()` gains `n_repeat`: independent spatial-blocking repeats.
  Metrics are averaged within each repeat and reported with the
  **between-repeat** standard deviation (blocking randomness rather than
  fold noise); `fold_metrics` gains a `replicate` column; selection
  frequencies pool all repeats; out-of-fold predictions and thresholds
  refer to the first repeat. `cast()` passes `n_repeat` through.

# castSDM 0.15.0 (unreleased)

## Hyperparameter tuning, user background, reference fixes (P0 review round)

* `cast_fit()` gains `tune = TRUE`: a small per-engine grid search (RF `mtry`
  scored by out-of-bag TSS; MaxEnt feature classes x regularisation multiplier
  scored by stratified random-fold TSS), informed by the biomod2/flexsdm grids and
  trimmed for cost. Combinations that fail to fit score `NA`; failing grids
  keep the fixed defaults with a warning. `cast_cv(tune = TRUE)` runs the
  grid inside every outer training fold (nested, leak-free);
  `cast()` passes `tune` / `tune_folds` through and reuses the training-split
  hyperparameters for the full-data refit.
* `cast_fit()` exposes `maxent_classes`, `maxent_regmult` and `rf_mtry` for
  explicit hyperparameter control.
* `cast_background()` gains `user_table` (user-defined background from exact
  points) and `bias_raster` (target-group background: cells drawn with
  probability proportional to a bias surface; Phillips et al. 2009), closing
  the gap between the package's own reference list and its feature set.
* The moving-window Boyce index no longer drops ratio-0 windows: only
  undefined 0/0 windows are excluded, aligning with ecospat.boyce and
  removing an optimistic bias that propagated into ensemble weights.
* `predict_single_model()` passes `clamp` explicitly to maxnet: the MaxEnt
  engine no longer clamps predictions silently to the training range while
  the other engines extrapolate. Clamping is now solely the package-level
  `clamp` argument of `cast_predict()` / `cast_ensemble_raster()`.
* Aligned the ensemble-score documentation with the implemented
  >=2-components rule.
* Removed the dead internal helper `find_tss_threshold()`.

# castSDM 0.14.0 (unreleased)

## Model defaults follow the SDM literature; 0.12.0 stubs removed

* BREAKING: `cast_fit()` / `cast_cv()` default `rf_ntree` changed from 300 to
  500. Fitted models and cached CV outputs must be recomputed.
* `cast_select()` bounds its search cost with a response-stratified subsample
  (every presence row kept, only the background evenly thinned) instead of a
  plain systematic subsample, so a large background (e.g. ~25 presences in
  10,000 rows) no longer starves the inner folds of the minority class.
* BREAKING: the 0.12.0 defunct stubs are removed outright --
  `cast_sensitivity()`, `cast_dose_response()`, `cast_effect_support()`,
  `cast_necessity()` and their `plot()`/`print()` methods no longer exist.
* Documentation: `plot.cast_importance()` describes the forward-selection
  path (not permutation importance); ensemble fallbacks and empty-selection
  wording updated.

# castSDM 0.13.0 (unreleased)

## Stage 2 is now a spatial forward search

* BREAKING: `cast_select()` stage 2 no longer calibrates a shift-effect
  statistic against a permutation null. It now runs a forward search on the
  inner cross-validated loss (Brier by default, `"auc"` optional) of a
  probability random forest: spatial folds when coordinates exist, starting
  from the prespecified set (or the best pair), admitting a candidate only
  when its paired improvement exceeds a 2-SE guard, and stopping by itself.
  There is no predictor-count cap (`ncov`/`maxncov` removed), no p-values,
  and no fallback set: an empty selection honestly means nothing improved
  on the intercept-only model. `n_perm` and `shift_size` are removed;
  `cast()` gains `select_metric` / `select_tolerance` / `select_n_folds`.
* `scores` now carries the admission `step_added` (`0` for prespecified) and
  `loss_gain` instead of `interventional_effect` / `p_value` /
  `null_threshold` / `passed_null` / `fallback`; `diagnostics` carries the
  forward `path`, `inner_method`, `null_loss`, `final_loss` and `n_fits`
  instead of null-distribution summaries. `cast_importance()` reports the
  admission path. Existing selection caches and downstream model/CV outputs
  must be recomputed.

# castSDM 0.12.0 (unreleased)

## One shift, one map, hard masking

* BREAKING: `cast_effect_table()` and `cast_effect_map()` now take a single
  raw-unit shift per driver (`shift`, default `1` in `shift_type = "raw"`;
  `"sd"` converts through the stored training SDs) instead of a symmetric
  shift set. Outputs are `mean_abs_dHSS` / `mean_signed_dHSS` over
  supported rows or cells only, with `n`, `n_supported`, `support` and a
  `masked` flag. Units outside the training quantile box are masked (`NA`
  estimates), not ranked. `outside_range_fraction`, `pct_gain` / `pct_loss`,
  `median_signed_dHSS`, `max_gain` / `max_loss` and `n_shifts` are removed;
  existing effect outputs must be recomputed.
* BREAKING: `cast_dose_response()`, `cast_effect_support()`,
  `cast_necessity()` and `cast_sensitivity()` (including the
  `marginaleffects` backend) are removed; calls abort with a forwarding
  error. `cast_select(method = "tramicp")` and its `environment` /
  `icp_*` arguments are removed, as are the `select_environment` /
  `select_icp_*` arguments of `cast()` and `cast_cv()`.
* `cast_select()` stage 2 keeps the shift-effect statistic but calibrates it
  against a within-stratum permutation null: each survivor is shuffled only
  among rows with similar values on the other survivors (one k-means
  stratification per predictor), so the null respects the observed joint
  support. The second attribution column (`perm_importance`), `p_adjusted`
  and `importance_agreement` are removed; `cast_importance()` reports the
  single conditional-effect column. Existing selection caches and downstream
  model/CV outputs must be recomputed.

# castSDM 0.11.0 (unreleased)

## Optional invariant selection and scenario comparisons

* `cast_select(method = "tramicp", environment = ...)` delegates exhaustive
  binary-logistic invariant selection to the optional tramicp package. It uses
  supplied environment groups, not automatic spatial partitions, and preserves
  empty/no-accepted-set results without fallback selection. The output does not
  establish ecological causality or identify an adjustment set.
* `cast()` forwards the environment column and ICP settings to each training
  screen. `cast_cv()` protects training-data arguments and retains empty/failed
  fold statuses, including diagnostics on all-fold failure conditions.
  For invariant selection, `cast()` propagates all-fold failure rather than
  discarding its diagnostics and substituting hold-out evaluation.
* Retired selection arguments and unknown methods now raise errors instead
  of being ignored or replaced with `two_stage`. Removed an unused binning
  helper and unused internal arguments; AUC and TSS now share one ROC
  calculation, and GAM scenario comparisons avoid an unused data copy.
* `cast_sensitivity(backend = "marginaleffects", model = "gam")` provides
  signed rowwise scenario contrasts through marginaleffects without changing
  the native default. It reports suitability contrasts, not causal effects or
  calibrated occurrence probabilities; no standard errors are computed.

## Correct support evaluation and causal interpretation

* Single-predictor MaxEnt fits preserve data-frame dimensions and support the
  linear-only feature set without changing the default background augmentation.
  Nested spatial CV now reports fold-level fitting errors rather than silently
  discarding failed folds.
* `cast_select(keep = ...)` protects prespecified predictors during thinning,
  null screening and the complexity cap; they count toward `ncov` and cannot
  be silently dropped. `kept_by_design` and `selected_reason = "prespecified"`
  distinguish this decision from statistical evidence. `cast(select_keep = ...)`
  passes the same set to the training screen and every nested CV fold. This
  safeguard does not discover or verify a causal adjustment set.
* `cast_effect_map()` adds `support_<driver>` layers and `support_probs`.
  Each layer reports the fraction of requested shifts inside the training
  quantile box per cell. Attached-table support remains the minimum per-shift
  coverage across cells, not the mean of the new layer. Effects remain unmasked.
* Dose-response curves now average paired engine deltas, matching tables and
  maps when a model prediction is missing for only one member of a pair.
* Corrected the Hooker, Mentch and Zhou (2021) journal and DOI.
* Support fractions now evaluate `newdata`, not just the training population,
  and require both baseline and shifted rows to lie inside all predictors'
  training quantile bounds. Table and curve diagnostics use the same complete
  rows as their effect estimates; `max_rows` and `support_probs` are validated.
* `range_supported` replaces the misleading `estimable` curve column. Coverage
  of at least 0.5 is a descriptive range screen, not causal estimability.
  Missing coverage is displayed as unknown, not as supported.
* Correction to the 0.10.0 description below: a quantile box does not establish
  joint positivity, and additive shifts can leave joint support. Contrasts
  outside the box are still returned, not filtered out. Disagreement with
  permutation importance does not identify proxies; selection does not find
  a valid causal adjustment set. Existing support outputs must be recomputed.

## Stage-1 ranking sees curvature; stage-2 output is capped by sample size

* `cast_select()` stage 1 now ranks by a univariate quadratic-logistic
  signal (the smaller p-value of the two `poly(x, 2)` terms), so U-shaped
  drivers outrank noise that a linear correlation would tie with.
  Predictors whose GLM fails fall back to the marginal-correlation order.
* The retained set is capped at `ncov` predictors (new argument, default
  `ceiling(log2(n_presence))`, at most `maxncov = 12`), ordered by the
  interventional effect. When nothing clears the null, the fallback keeps
  the top `ncov` by effect instead of the whole stage-1 set.
* `scores` gains `stage1_p`, `stage1_rank`, `effect_rank` and
  `selected_reason` (`"null"`, `"null+top-ncov"`, `"fallback-top-ncov"`,
  `"full"`, `"excluded"`); `plot.cast_select()` now draws the
  interventional effect. `cast()` gains `select_ncov` / `select_maxncov`.
* `cast_effect_table()` gains a `support` column (worst 1-99% support
  fraction over the driver's shift set, the range diagnostic
  `cast_effect_support()` reports per shift), and two paired plots:
  `plot.cast_effect_table()` (magnitude, direction, hollow = low support)
  and `plot.cast_necessity()` (held-out AUC cost with fold range).
* Fixed: predicting from a fit object reloaded in a fresh session (e.g. via
  `readRDS`) silently returned all-`NA` contrasts, because the engine
  namespaces that register the `predict` S3 methods were never loaded.
  `predict_single_model()` now loads the engine namespace before predicting.
* Existing selection caches and downstream model/CV outputs must be
  recomputed.

# castSDM 0.10.0

## Stage-2 selection is now an interventional contrast

* `cast_select()` selects on the **interventional effect**: the change a
  predictor causes in the fitted probability when it is shifted while every
  other predictor stays at its observed value, averaged over `+shift_size` and
  `-shift_size` training SD. The permutation null is retained, so calibration
  still compares like with like. `scores` gains
  `interventional_effect`; `perm_importance` stays as a diagnostic.
* Why: permutation breaks a predictor's correlation with the others, so for
  collinear predictors the permuted rows leave the observed data support and
  the score is governed by the model's extrapolation behaviour (Hooker, Mentch
  & Zhou 2021). An interventional shift keeps the rest of the vector observed.
* `diagnostics$importance_agreement` reports the Spearman agreement between the
  two statistics; large disagreement marks predictors the forest leans on but
  barely responds to when changed, which is the signature of a collinear
  stand-in.
* New arguments `shift_size` and `max_rows`. Existing selection caches and
  downstream model/CV outputs must be recomputed.

## Interventional effect products gain a positivity diagnostic

* `cast_dose_response()` sweeps the size of an additive shift and reports the
  whole curve, so a saturating or asymmetric response is no longer collapsed to
  one number. `cast_effect_support()` reports, per driver and shift size, the
  fraction of observed predictor vectors still inside the training support.
* The support rule makes positivity operational: a shift answered mostly by
  extrapolation is flagged `estimable = FALSE`, never silently answered anyway.
* A shift that leaves the training range everywhere is refused rather than
  answered. `plot()` methods for both objects.
* `cast_importance()` now reports both attribution columns and the rank
  agreement, and its plot shows the interventional effect.

# castSDM 0.9.6

* Effect maps now average paired changes across models before taking their
  magnitude, matching effect tables even when model responses cancel. Both
  products use the same prediction implementation and per-cell summaries.
  `n` counts complete cells/rows; `n_shifts` reports the intervention count.
* Effect tables accept predictor-only frames, reject invalid shifts explicitly,
  and report `outside_range_fraction` (a marginal support warning, not a joint
  positivity test). Table and map omit non-finite predictor rows consistently.
* Stage-2 importance references are now feature-specific, rather than pooled
  across features. `passed_null` and `fallback` distinguish null exceedance
  from retaining the stage-1 set when nothing passes. Existing selection and
  downstream model/CV caches must be recomputed; old results are historical.
* Documentation separates model responses, RF predictive necessity and causal
  identification. Agreement of the two diagnostics is not an identification
  test. Citation metadata now follows the installed package version.

# castSDM 0.9.5

* Fixed: `cast_project_raster()` reported a meaningless `centroid_shift_km` on
  any projected grid. It fed the current and future centroids to a haversine
  formula, which assumes decimal degrees, so a raster in metres (e.g. an Albers
  or Web Mercator grid — the usual case for a national 1 km stack) produced
  shifts inflated by orders of magnitude: a real 24.7 km range shift was
  reported as 15915.1 km. The call site now dispatches on the raster's CRS,
  using haversine for lon/lat grids and planar distance scaled by
  `terra::linearUnits()` otherwise. `cast_project()`'s data-frame path is
  unchanged; its documented contract is EPSG:4326. No other projection
  statistic was affected, so existing suitability and range-size outputs stand.

# castSDM 0.9.4

* Fixed: `cast_effect_map()` aborted with `'data' must be a data.frame, not a
  matrix or an array` for every engine except `rf`. It handed each raster block
  to the engine predictors as a matrix, which `predict.gbm()` and `mgcv`'s
  predict method reject because they route through `model.frame()`. Effect maps
  from a `gam` fit or an ensemble containing one were therefore unreachable. `cast_effect_table()`, `cast_predict()` and `cast_predict_tiled()`
  were never affected.

# castSDM 0.9.3

* Fixed: `cast_necessity()` aborted with `length(object) == 1 is not TRUE`
  whenever a spatial fold had to be skipped. The skip logic was correct, but
  the warning reporting it used two `cli` pluralisation markers with no
  length-one quantity in scope, so the warning itself errored. This hit any
  species sparse enough that a fold contains no presences, which is exactly
  when the skip was needed.

# castSDM 0.9.2

* `cast_necessity()` gains a `num_threads=` argument passed through to
  `ranger`. It defaults to 1 (bit-for-bit reproducible) and lets callers
  parallelise the many refits — one full model plus one per driver, per fold —
  which matters when knocking out a full predictor stack across many species.

# castSDM 0.9.1

* `cast_necessity()` gains an optional `folds=` argument: an integer vector
  assigning each row of `data` to a fold. When supplied it overrides internal
  fold construction and `block_method`, so a caller holding pre-computed or
  frozen spatial folds (e.g. a pre-registered validation protocol) can run the
  knockout on exactly those folds. The returned object reports
  `block_method = "custom"` in that case.

# castSDM 0.9.0

The package's claim is narrowed to what it can defend: **attribution as an
audited pair**. `cast_effect_table()` / `cast_effect_map()` report the
interventional response to each driver, and the new `cast_necessity()`
reports what dropping that driver costs in held-out AUC. Where the two
disagree, the driver is substitutable by a collinear partner and attribution
to it is not identified. Variable selection is no longer presented as causal
at all: it is a two-stage screen scoped to parsimony and projection
robustness.

## Breaking changes

* `cast_select()` now takes `method = c("two_stage", "full")` only. The
  conditional (CPI) and DML selectors, the `"rf"` benchmark, and the
  `alpha`, `min_vars`, `max_candidates`, `dml_folds`, `force_include` and
  `n_folds` arguments are removed. Retired arguments land in `...` and warn
  rather than silently changing the screen.
  - Stage 1: rank by absolute marginal association, greedily keep predictors
    with pairwise |r| <= 0.7 (Dormann et al. 2013).
  - Stage 2: keep predictors whose random-forest permutation importance
    exceeds the 95th percentile of a null built by refitting on `n_perm`
    permuted responses (Altmann et al. 2010). A bare `importance > 0` rule
    retains roughly half of all uninformative predictors, because the null is
    centred on zero rather than bounded by it.
* `cast()` gains `select_n_perm` and drops `select_alpha`,
  `select_min_vars`, `select_max_candidates` and `select_n_folds`;
  `select_method` defaults to `"two_stage"`.
* `cast_effect_table()` / `cast_effect_map()` average over a frozen symmetric
  shift set (`shifts = c(-2, -1, 1, 2)` SD) instead of one arbitrary step,
  and report magnitude (`mean_abs_dHSS`) separately from direction
  (`mean_signed_dHSS`). Effect estimates no longer carry confidence
  intervals; a single signed step at one magnitude was not a stable ranking.
* `cast_screen_comparison()` and its `new_*` / `plot` methods are removed.
* `cast_cv()` now returns `oof`, the out-of-fold prediction surface, which
  `cast_ensemble()` needs to threshold the ensemble itself.

## New

* `cast_necessity()`: per-driver knockout diagnostic. Builds its own spatial
  folds and refits both the full and the knocked-out model inside every
  training fold, so `mean_dAUC` is an out-of-sample cost rather than an
  in-sample importance score. `pct_folds_positive` is reported so a stricter
  rule can be applied without refitting.

## Bug fixes

* `cast_ensemble()`: the ensemble score no longer silently substitutes 0 for
  a missing CBI or drops components with `na.rm`; a model with an incomplete
  metric row is excluded and warned about, and an all-NA score set aborts
  instead of producing uniform weights.
* `cast_ensemble()`: the ensemble threshold is now optimised on the ensemble
  out-of-fold surface rather than averaging per-model thresholds (which
  optimised nothing). Older `cast_cv` objects without `oof` fall back to the
  weighted mean of per-model thresholds, with a warning.
* `cast_ensemble()`: non-finite per-model predictions renormalise the weights
  per cell instead of poisoning the row or excluding the whole model, and a
  multi-layer mask no longer misaligns per-block cell indexing.
* `cast_ensemble()`: the early return when outputs already exist now carries
  the weights and threshold instead of `NULL`.
* `cast_cv()`: the spatial-buffer exclusion no longer builds a full n x n
  distance matrix, which exhausted memory on national data sets.
* `cast_predict_tiled()`: tiles are folded into the output as they are
  produced instead of being accumulated in a list, restoring the documented
  one-tile-at-a-time memory bound.
* `cast_project()`: change-class tallies use `terra::freq()` instead of
  reading the whole change raster into memory.
* Basemaps are read, reprojected and validated once per session, and a CRS
  carrying no EPSG code no longer errors the reprojection guard.
* `plot.cast_predict()` switches to `geom_raster()` on large grids, matching
  `plot.cast_ensemble()`.
* `summary.cast_result()` no longer emits an empty "best model" line when
  every AUC is NA.

# castSDM 0.8.0

Release refactor: a single, focused niche — conditional variable selection
that separates true ecological drivers from collinear bystanders. The
double-machine-learning (DML) selector, the ensemble-of-small-models (ESM)
rare-species route, and the self-built multi-species batch/replicate
infrastructure were removed; the remaining conditional (CPI) selector was
re-audited for hand-tuned truncation parameters.

## Breaking changes

* `cast_select(method = "cpi")` is now the only conditional selector
  (`method = "rf"` remains as the associational benchmark). The DML selector
  and its `dml_folds` / `select_dml_folds` arguments are removed; use
  `n_folds` / `select_n_folds`.
* Causal naming is dropped in favour of conditional naming: the importance
  reporter is now `cast_importance()` (was `cast_effect()`) and the what-if
  mapper is `cast_sensitivity()` (was `cast_counterfactual()`).
* Removed `cast_esm()`, `cast_rep()`, `cast_batch()`, `cast_batch_resume()`,
  `cast_run_from_config()`, `cast_config_template()`, and
  `cast_worker_budget()` (plus their `new_*`/`print`/`plot` methods). The
  package now targets single-species workflows; orchestration is left to the
  caller.

## Parameter audit (hand-tuned truncation removed)

* `max_candidates = NULL` (was a hidden 30-candidate RF pre-screen): every
  non-constant predictor is tested conditionally by default; a positive
  integer still enables an optional RF pre-screen for computational
  feasibility.
* `min_vars = 0` (was 3): an empty selection is allowed when nothing passes
  FDR. Ecological priors now enter only through `force_include`; topped-up
  predictors are flagged `fallback`.
* Knockoff estimator: predictors are Gaussian-quantile-transformed
  (rank -> `qnorm`) before `create.second_order()` so the multivariate-Gaussian
  exchangeability assumption holds for skewed bioclimatic predictors, and a
  **single** knockoff draw is used (the previous median-of-`knockoff_reps`
  p-value was not a valid pooled p-value). `knockoff_reps` is removed.
* The silent 200-tree cap on the RF nuisance/benchmark forests is removed;
  `num_trees` now passes through unchanged (default 300).
* `n_blocks` for `inference = "block"` is data-adaptive
  (~`min(50, max(20, n/20))`) and no longer hard-coded.

## Bug fixes

* Degenerate CPI significance layers (constant aggregated log-loss
  differences) now report `p = 1` instead of `NA`.
* Removed stale references to the deleted batch/ESM/replicate/DML code paths
  from printing, plotting, and the ODMAP report.

# castSDM 0.7.0

## OpenCodeReview hardening pass

Full-repository scan (alibaba/open-code-review) + fix round:

* `cast_predict_tiled()`: fixed a critical double-skip bug (the NA prototype
  written at init caused the write-back loop to skip prediction on first
  runs, leaving all-NA outputs) and a Windows file-lock issue (final write
  no longer re-opens the output file).
* `cast_ensemble_raster()`: cross-model SD now counts contributors per
  block, the mask geometry is validated before use, and empty
  model intersections abort with a clear error.
* `make_spatial_folds()`: degenerate-safe binning (constant coordinates,
  fewer distinct values than folds, kmeans guard).
* `cast_vif()`, `cast_fit()`: non-finite / non-numeric predictors are
  rejected with targeted errors instead of silent coercion.
* `cast_background()`: the background set is topped back up when cells are
  NA in layers other than the first.
* `cast_report_odmap()`: null-safe screen diagnostics.
* `cast_study_area()`: robust CRS handling (unconditional idempotent
  transform; non-EPSG representations supported).
* `plot.cast_screen_comparison()`: named retention counts (fixed NA
  subscripting).
* `.cast_digest()`: the no-`digest` fallback no longer overflows 32-bit
  integers.
* Deduplicated the ensemble score/weight computation into shared helpers
  (`.cast_ensemble_scores()`, `.cast_ensemble_weights()`).

## Consensus selection across spatial folds

* `cast_cv()` now stores `selection_freq`: each predictor's fold-level
  selection frequency, the package's spatial-stability diagnostic.
* New `cast_consensus()` aggregates the fold selections into a consensus
  variable set (predictors retained in at least `threshold` of folds,
  default 0.5) and returns a `cast_select` object that plugs directly into
  `cast_fit()`.

## Defect fixes

* `cast_project()` marks cells with non-binary predictions as `NA` instead of
  an empty-string change class; summary counts ignore them explicitly.
* `cast_ensemble()` excludes models with non-finite predictions (with a
  warning) and renormalises weights, instead of silently zeroing them.
* `cast_predict()` errors with the missing column names when a prediction
  grid lacks fitted predictors.
* CPI confidence intervals are clamped at zero (CPI is non-negative).
* Selection scores flag `fallback` (kept through the `min_vars` floor)
  and `forced` (kept through `force_include`) predictors; the RF baseline
  in `cast_screen_comparison()` is budget-matched to CPI.
* Spatial-block CPI inference (cluster-robust t on block means) added as the
  default `inference = "block"`, with `"fold"` and `"observation"` kept for
  comparison.

# castSDM 0.6.0

## New core

* `cast_screen_comparison()` contrasts the castSDM conditional predictive-impact
  screen against the associational baselines researchers commonly use
  (correlation filter, stepwise VIF, univariate marginal screen, and
  random-forest permutation importance) on the same shared candidate pool.
* `method = "rf"` is retained as a conventional permutation-importance
  benchmark for comparison.
* `cast_cv()` re-runs selection inside every outer training fold and stores
  fold-specific selections, preventing feature-selection leakage.

## Plotting and stability

* China maps always show the complete, standard national frame plus the South
  China Sea inset; a range-restricted species is never cropped to its coloured
  cells.
* Suitability maps use a pale grey to deep teal-blue sequential ramp whose
  low anchor equals the basemap fill; range-change maps use a refined
  gain/loss/stable-present palette; what-if maps diverge around a neutral
  grey midpoint.
* `plot.cast_select()` gains a `top` argument and colours predictors by
  ecological class; `plot.cast_cv()` fold maps share the full-China frame.

# castSDM 0.2.0--0.5.1

Earlier experimental releases explored DAG, role-prior, CATE, RF-only, DML,
ESM, and stable/invariance screening designs. These interfaces are retired in
0.8.0.
