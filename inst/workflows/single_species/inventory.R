# Read future scenario table prepared by case_manifest_inventory().
case_inventory_read_future <- function(cfg) {
  p <- cfg$future_layers_csv
  if (is.null(p) || !length(p) || is.na(p) || !nzchar(p) || !file.exists(p)) {
    stop("Future scenario manifest table not found: ", p)
  }
  utils::read.csv(p, stringsAsFactors = FALSE)
}
