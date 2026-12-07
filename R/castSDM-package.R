#' @keywords internal
"_PACKAGE"

#' @section Overview:
#' \pkg{castSDM} is a general-purpose, taxon- and region-agnostic species
#' distribution modeling toolkit pairing a leak-free spatial SDM backbone
#' (`RF`, `MaxEnt`, `GAM`) with **Nonlinear Spatial+ Spatial Deconfounding**
#' via [cast_deconfound()] and [cast_deconfound_raster()].
#'
#' @section Quick Start:
#' ```
#' protocol <- cast_protocol(
#'   models = c("rf", "maxent", "gam"),
#'   select_method = "collinear_bic",
#'   cv_k = 5, num_threads = 4
#' )
#' run <- cast_run(species_data, protocol = protocol)
#' dc <- cast_deconfound(run)
#' plot(dc, type = "diagnostics")
#' plot(dc, type = "curves")
#' r_dc <- cast_deconfound_raster(dc, current_raster, future_raster, "deconfounded.tif")
#' plot(dc, type = "maps", raster = r_dc)
#' ```
#'
#' @importFrom cli cli_abort cli_warn cli_inform
#' @importFrom stats predict cor sd median var na.omit lm
#' @importFrom utils head
NULL

# Suppress R CMD check NOTEs for non-standard evaluation variables
utils::globalVariables(c("self", ".data", "index", "x_tmp"))
