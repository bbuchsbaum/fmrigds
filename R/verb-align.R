#' Align subjects into a consensus space
#'
#' @param x A plan, source, or realised GDS
#' @param family A [`MapFamily`] object describing per-subject transforms
#'
#' @return Updated plan
#' @examples
#' sp_from <- space_basis(2, "native")
#' sp_to <- space_basis(2, "group")
#' g <- as_gds(
#'   list(beta = array(1:4, c(2, 2, 1)), var = array(0.1, c(2, 2, 1))),
#'   space = sp_from, subjects = c("s1", "s2"), contrasts = "c1"
#' )
#' fam <- OrthogonalFamily(
#'   name = "rot", from_space = sp_from, to_space = sp_to,
#'   matrices_by_subject = list(s1 = diag(2), s2 = diag(2))
#' )
#' aligned <- align(g, fam) |> compute()
#' space(aligned)
#' @export
align <- function(x, family) {
  plan <- as_plan(x)
  fam <- if (is.character(family)) {
    get_map_family(plan, family)
  } else {
    if (!inherits(family, "gds_map_family")) {
      stop("`family` must be a MapFamily or the name of a registered family", call. = FALSE)
    }
    family
  }

  plan <- register_map(plan, fam, overwrite = TRUE)

  add_op(plan, op_align_to_group(family = fam, family_name = fam$name))
}

#' Eagerly align subjects and compute immediately
#'
#' @param x Plan, source, or realized GDS
#' @param ... Arguments passed to align(), then compute()
#'
#' @return A realized GDS object
#' @noRd
align_eager <- function(x, ...) {
  compute(align(x, ...))
}
