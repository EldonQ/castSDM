#' @keywords internal
"_PACKAGE"

#' @section Overview:
#' \pkg{castSDM} is a general-purpose, taxon- and region-agnostic species
#' distribution modeling toolkit pairing a leak-free spatial SDM backbone
#' (`RF`, `MaxEnt`, `GAM`) with **G-computation counterfactual environmental
#' explanation** and **spatial-block repeated-refit response direction
#' consistency** via [cast_explain()] and [cast_explain_raster()].
#'
#' @section Quick Start:
#' ```
#' protocol <- cast_protocol(
#'   models = c("rf", "maxent", "gam"),
#'   select_method = "collinear_bic",
#'   cv_k = 5, num_threads = 4
#' )
#' run <- cast_run(species_data, protocol = protocol)
#' ex <- cast_explain(run, newdata = site_now, future_data = site_future)
#' r_ex <- cast_explain_raster(run, current_raster, future_raster, filename = "explain.tif")
#' plot(r_ex, type = "triptych")
#' ```
#'
#' @importFrom cli cli_abort cli_warn cli_inform
#' @importFrom stats predict cor sd median var na.omit lm
#' @importFrom utils head
NULL

# Suppress R CMD check NOTEs for non-standard evaluation variables
utils::globalVariables(c("self", ".data", "index", "x_tmp"))
