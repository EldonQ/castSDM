#' @keywords internal
"_PACKAGE"

#' @section Overview:
#' \pkg{castSDM} is a general-purpose, taxon- and region-agnostic species
#' distribution modeling toolkit pairing a leak-free spatial SDM backbone
#' (`RF`, `MaxEnt`, `GAM`, `GLM`, `GBM`) with **site-level smooth counterfactual climate
#' attribution** (G-computation across `GAM + MaxEnt + GLM`) and **training-only
#' smooth-peer consensus uncertainty zoning** (`0.70` resampling + `0.30` smooth
#' peer voting) with negligible-change masking (`min_change = 0.01`) via
#' [cast_explain()] and [cast_explain_raster()].
#'
#' @section Quick Start:
#' ```
#' # Stage 1-2: Leak-free screening, multi-engine fitting & spatial evaluation
#' sel <- cast_select(train_df, response = "presence", method = "collinear_bic")
#' fit <- cast_fit(train_df, screen = sel, models = c("gam", "maxent", "rf", "glm", "gbm"))
#' ev  <- cast_evaluate(fit, test_df, threshold_method = "max_tss")
#'
#' # Stage 3-4: Site-level climate attribution & consensus reliability maps
#' ex <- cast_explain(fit, newdata = cur_pts, future_data = fut_pts,
#'                    data = train_df, mode = "both")
#' r_ex <- cast_explain_raster(fit, current_raster, future_raster,
#'                             data = train_df, filename = "explain.tif")
#' plot(r_ex, type = "triptych")
#' ```
#'
#' @importFrom cli cli_abort cli_warn cli_inform
#' @importFrom stats predict cor sd median var na.omit lm
#' @importFrom utils head
NULL

# Suppress R CMD check NOTEs for non-standard evaluation variables
utils::globalVariables(c("self", ".data", "index", "x_tmp"))
