#' Create a voxel space from a NIfTI file
#'
#' @param path Path to a NIfTI file (.nii or .nii.gz)
#' @param mask Optional path to a mask NIfTI or a neuroim2::NeuroVol
#'
#' @return A `space_voxel` object
#' @export
#' @examples
#' # if (requireNamespace("neuroim2", quietly = TRUE)) {
#' #   sp <- space_from_nifti(system.file("extdata", "tiny.nii", package = "fmrigds"))
#' # }
space_from_nifti <- function(path, mask = NULL) {
  if (!requireNamespace("neuroim2", quietly = TRUE)) {
    stop("neuroim2 package is required for space_from_nifti", call. = FALSE)
  }
  if (!file.exists(path)) stop("NIfTI file does not exist: ", path, call. = FALSE)
  hdr <- neuroim2::read_header(path)
  dim_all <- as.integer(hdr@dims)
  if (length(dim_all) < 3L) {
    stop("NIfTI dimensionality must be at least 3", call. = FALSE)
  }
  spatial_dim <- if (length(dim_all) >= 3L) dim_all[1:3] else dim_all
  affine <- neuroim2::trans(hdr)

  mask_bitmap <- NULL
  if (!is.null(mask)) {
    mask_vol <- if (is.character(mask)) neuroim2::read_vol(mask) else mask
    if (!inherits(mask_vol, "NeuroVol")) stop("mask must be a path or a NeuroVol", call. = FALSE)
    .check_mask_affine(affine, neuroim2::trans(neuroim2::space(mask_vol)))
    mask_bitmap <- as.array(mask_vol) > 0
  }
  space_voxel(dim = spatial_dim, affine = affine, mask_bitmap = mask_bitmap, storage = if (is.null(mask_bitmap)) "dense" else "packed")
}

#' Subset a space by sample indices
#'
#' @param space A `gds_space` object
#' @param idx Integer or logical index for the sample axis
#' @param pack Logical; when TRUE and `space` is a dense voxel space, return a
#'   packed voxel space using `idx` as the new mask indices.
#'
#' @return A new space object with samples restricted
#' @export
#' @examples
#' sp <- space_parcels(letters[1:5])
#' space_subset(sp, 2:4)
space_subset <- function(space, idx, pack = FALSE) {
  if (inherits(space, "space_parcels")) {
    if (is.logical(idx)) idx <- which(idx)
    lookup <- space$lookup
    if (is.data.frame(lookup) && nrow(lookup) == length(space$labels)) {
      lookup <- lookup[idx, , drop = FALSE]
    }
    space_parcels(labels = space$labels[idx], lookup = lookup, membership = NULL)
  } else if (inherits(space, "space_sample_labels")) {
    if (is.logical(idx)) idx <- which(idx)
    space_sample_labels(labels = space$labels[idx])
  } else if (inherits(space, "space_voxel")) {
    if (is.logical(idx)) idx <- which(idx)
    if (identical(space$storage, "packed") && !is.null(space$mask_idx)) {
      space$mask_idx <- as.integer(space$mask_idx[idx])
      space$mask_bitmap <- NULL
      return(space)
    }
    # dense voxel space: optionally produce a packed subset
    if (isTRUE(pack)) {
      space$mask_idx <- as.integer(idx)
      space$mask_bitmap <- NULL
      space$storage <- "packed"
      return(space)
    }
    warning("space_subset: dense voxel space cannot be reduced; returning original space (set pack=TRUE to convert)", call. = FALSE)
    space
  } else {
    stop("Unsupported space type for subsetting", call. = FALSE)
  }
}

#' Compute a common mask between two spaces
#'
#' @param g1 First GDS or space
#' @param g2 Second GDS or space
#' @param rule Either "intersection" or "union"
#'
#' @return A list with integer indices `idx1` and `idx2` for subsetting each.
#'   For a union, missing voxels have `NA` indices and are filled with `NA`
#'   by [apply_common_mask()]. Both grids must share a voxel-to-world affine.
#' @export
#' @examples
#' m1 <- array(c(TRUE, FALSE, TRUE, TRUE), c(2, 2, 1))
#' m2 <- array(c(TRUE, TRUE, FALSE, TRUE), c(2, 2, 1))
#' sp1 <- space_voxel(c(2,2,1), diag(4), mask_bitmap = m1,
#'   storage = "packed")
#' sp2 <- space_voxel(c(2,2,1), diag(4), mask_bitmap = m2,
#'   storage = "packed")
#' common_mask(sp1, sp2, rule = "intersection")
common_mask <- function(g1, g2, rule = c("intersection", "union")) {
  rule <- match.arg(rule)
  s1 <- if (inherits(g1, "gds_space")) g1 else g1$space
  s2 <- if (inherits(g2, "gds_space")) g2 else g2$space
  if (!(inherits(s1, "space_voxel") && inherits(s2, "space_voxel"))) {
    stop("common_mask requires voxel spaces", call. = FALSE)
  }
  if (!identical(s1$dim, s2$dim)) stop("Voxel dims differ; cannot combine", call. = FALSE)
  .check_mask_affine(s1$affine, s2$affine)
  m1 <- s1$mask_idx %||% seq_len(prod(s1$dim))
  m2 <- s2$mask_idx %||% seq_len(prod(s2$dim))
  set <- if (identical(rule, "intersection")) intersect(m1, m2) else union(m1, m2)
  # map back to packed sample indices for each
  list(idx1 = match(set, m1), idx2 = match(set, m2))
}

#' Apply a common mask to two realised GDS objects
#'
#' @param g1 First GDS
#' @param g2 Second GDS
#' @param rule Mask rule ("intersection" or "union")
#'
#' @return A list with subsetted `g1`, `g2`, and indices `idx1`, `idx2`
#' @examples
#' sp1 <- space_voxel(c(2L, 2L, 1L), diag(4), mask_idx = c(1L, 2L, 3L), storage = "packed")
#' sp2 <- space_voxel(c(2L, 2L, 1L), diag(4), mask_idx = c(2L, 3L, 4L), storage = "packed")
#' g1 <- as_gds(list(beta = array(1:3, c(3, 1, 1)), var = array(1, c(3, 1, 1))),
#'              space = sp1, subjects = "s1", contrasts = "c1")
#' g2 <- as_gds(list(beta = array(4:6, c(3, 1, 1)), var = array(1, c(3, 1, 1))),
#'              space = sp2, subjects = "s2", contrasts = "c1")
#' aligned <- apply_common_mask(g1, g2, rule = "intersection")
#' dim(assay(aligned$g1, "beta"))
#' @export
apply_common_mask <- function(g1, g2, rule = c("intersection", "union")) {
  rule <- match.arg(rule)
  stopifnot(inherits(g1, "gds"), inherits(g2, "gds"))
  cm <- common_mask(g1, g2, rule = rule)
  s1 <- cm$idx1; s2 <- cm$idx2
  voxels <- function(g) g$space$mask_idx %||% seq_len(prod(g$space$dim))
  target <- voxels(g1)[s1]
  absent <- is.na(s1)
  target[absent] <- voxels(g2)[s2[absent]]
  align_rows <- function(g, idx) {
    g$assays <- lapply(g$assays, function(a) a[idx, , , drop = FALSE])
    if (!is.null(g$row_data)) {
      g$row_data <- g$row_data[idx, , drop = FALSE]
      rownames(g$row_data) <- as.character(target)
    }
    g$space$mask_idx <- as.integer(target)
    g$space$mask_bitmap <- NULL
    g$space$storage <- "packed"
    g
  }
  list(g1 = align_rows(g1, s1), g2 = align_rows(g2, s2), idx1 = s1, idx2 = s2)
}

.check_mask_affine <- function(image, mask, tol = 1e-4) {
  if (length(image) != 16L || length(mask) != 16L ||
      any(!is.finite(image)) || any(!is.finite(mask)) ||
      max(abs(as.numeric(image) - as.numeric(mask))) > tol) {
    stop("Mask and image must have the same voxel-to-world affine. Resample first.", call. = FALSE)
  }
  invisible(NULL)
}
