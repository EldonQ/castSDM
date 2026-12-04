#' @keywords internal
"_PACKAGE"

#' @section Overview:
#' \pkg{castSDM} is a general-purpose species distribution modeling toolkit
#' focused on **counterfactual spatial effect maps**. Built on a lean,
#' leak-free spatial validation backbone (`RF`, `MaxEnt`, `GAM`), its core
#' workflow maps pixel-level suitability effects under real scenario contrasts
#' or explicit predictor interventions (`do(X_j = X_j + delta)`) using
#' [cast_effect_map()], [cast_attribution()] and [cast_compare()].
#'
#' Every spatial effect map is paired with three model-validity diagnostics on
#' the exact same native grid:
#' \enumerate{
#'   \item Empirical training-support (positivity) overlap masking.
#'   \item Within-model cross-algorithm directional agreement and paired effect SD.
#'   \item Context sensitivity and optional 2 x 2 factorial interaction effects.
#' }
#'
#' @section Quick Start:
#' ```
#' protocol <- cast_protocol(
#'   models = c("rf", "maxent", "gam"),
#'   select_method = "collinear_bic",
#'   cv_k = 5, num_threads = 4
#' )
#' run <- cast_run(species_data, protocol = protocol)
#' cmp <- cast_compare(run, current_raster, list(future = future_raster),
#'                     groups = list(climate = changing_vars))
#' eff <- cast_effect_map(run$fit_full, current_raster, drivers = "bio01",
#'                        shift = 2.0, filename = "effect_bio01.tif")
#' cast_plot_effect_map("effect_bio01.tif", layer = "effect_bio01",
#'                      title = "Counterfactual +2 C effect", legend = "dHSS",
#'                      signed = TRUE)
#' ```
#'
#' @importFrom cli cli_abort cli_warn cli_inform
#' @importFrom stats predict cor sd median var na.omit lm
#' @importFrom utils head
NULL

# Suppress R CMD check NOTEs for non-standard evaluation variables
utils::globalVariables(c("self", ".data", "index"))
