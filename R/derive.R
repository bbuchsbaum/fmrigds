#' Record a derivation operation in a plan
#'
#' @param x Plan or source
#' @param what Character vector of assays to derive
#' @param options Optional named list of options
#'
#' @return Updated plan
#' @examples
#' d <- data.frame(sample = "ROI", subject = c("a", "b"), contrast = "task",
#'                 beta = c(2, 4), var = c(1, 2))
#' p <- gds(d, format = "tabular")
#' assay(compute(derive(p, "se")), "se")
#' @export
derive <- function(x, what = c("var", "se", "t", "z"), options = list()) {
  plan <- as_plan(x)
  what <- unique(as.character(what))
  add_op(plan, op_derive(what, options))
}
