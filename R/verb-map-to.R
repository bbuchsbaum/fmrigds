#' Add a space transformation to a plan
#'
#' @param x Plan, source, or realised GDS
#' @param target_space Target space descriptor or identifier
#' @param map Mapping object (`map_linear`, base matrix or Matrix object)
#' @param uncertainty [`UncertaintyRule`] instance controlling variance propagation.
#'   Defaults to the rule stored in a `map_linear` object, or independent inputs
#'   when a matrix is supplied.
#' @param combine Optional evidence combiner when effect scale absent
#'
#' @return Updated plan
#' @export
map_to <- function(x,
                   target_space,
                   map,
                   uncertainty = UncertaintyRule("independent"),
                   combine = NULL) {
  if (missing(uncertainty) && inherits(map, "map_linear")) uncertainty <- map$uncertainty
  if (!inherits(uncertainty, "gds_uncertainty_rule")) {
    stop("`uncertainty` must be a gds_uncertainty_rule", call. = FALSE)
  }
  if (!is.null(combine)) {
    combine <- match.arg(combine, c("stouffer", "fisher"))
  }
  plan <- as_plan(x)
  add_op(plan, op_map(target_space, map, uncertainty, combine))
}

#' Eagerly apply space transformation and compute immediately
#'
#' @param x Plan, source, or realized GDS
#' @param ... Arguments passed to map_to(), then compute()
#'
#' @return A realized GDS object
#' @noRd
map_to_eager <- function(x, ...) {
  compute(map_to(x, ...))
}
