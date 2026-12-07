#' @keywords internal
"_PACKAGE"

#' @section Overview:
#' \pkg{castSDM} is a general-purpose, taxon- and region-agnostic species
#' distribution modeling toolkit pairing a leak-free spatial SDM backbone
#' (`RF`, `MaxEnt`, `GAM`) with **Spatial Cross-Fitted Doubly-Robust
#' Shift-Intervention Causal Inference (`DR-Shift` / `DR-Learner`)** via
#' [cast_causal_shift()] and [cast_causal_shift_raster()].
#'
#' @section Quick Start:
#' ```
#' protocol <- cast_protocol(
#'   models = c("rf", "maxent", "gam"),
#'   select_method = "collinear_bic",
#'   cv_k = 5, num_threads = 4
#' )
#' run <- cast_run(species_data, protocol = protocol)
#' dr <- cast_causal_shift(run, shift = c(bio01 = 2.0), num_threads = 4)
#' plot(dr)
#' r_dr <- cast_causal_shift_raster(dr, current_raster, "dr_shift_bio01.tif")
#' plot(dr, raster = r_dr)
#' ```
#'
#' @importFrom cli cli_abort cli_warn cli_inform
#' @importFrom stats predict cor sd median var na.omit lm
#' @importFrom utils head
NULL

# Suppress R CMD check NOTEs for non-standard evaluation variables
utils::globalVariables(c("self", ".data", "index"))
