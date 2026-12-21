#' Explain objects and plans
#'
#' Human-readable summary of a realised GDS or a lazy `gds_plan`.
#'
#' @param x A `gds` or `gds_plan`
#' @param ... Additional arguments ignored.
#' @return Invisibly returns `x` (and prints a summary)
#' @examples
#' g <- new_gds(list(beta = array(1:4, c(2, 2, 1)), var = array(1, c(2, 2, 1))),
#'              space_sample_labels(c("left", "right")), c("a", "b"), "task")
#' explain(g)
#' @export
explain <- function(x) UseMethod("explain")

#' @rdname explain
#' @method print gds
#' @export
print.gds <- function(x, ...) {
  explain(x)
  invisible(x)
}

#' @rdname explain
#' @method print gds_plan
#' @export
print.gds_plan <- function(x, ...) {
  explain(x)
  invisible(x)
}

.space_brief <- function(space) {
  if (inherits(space, "space_voxel")) {
    paste0("voxel dim=", paste(space$dim, collapse = "x"), 
           ", storage=", space$storage %||% "dense",
           if (!is.null(space$template_id)) paste0(", template=", space$template_id) else "")
  } else if (inherits(space, "space_parcels")) {
    n <- length(space$labels %||% list())
    paste0("parcels n=", n)
  } else if (inherits(space, "space_sample_labels")) {
    paste0("sample_labels n=", length(space$labels))
  } else if (inherits(space, "gds_space")) {
    paste0(space$type)
  } else {
    "unknown_space"
  }
}

#' @export
explain.gds <- function(x) {
  dims <- dim(assays(x)[[1]])
  cat("GDS\n")
  cat("  dims: ", paste(dims, collapse = " x "), " [sample x subject x contrast]", "\n", sep = "")
  cat("  space: ", .space_brief(x$space), "\n", sep = "")
  cat("  subjects: ", length(x$subjects), if (length(x$subjects)) paste0(" (", paste(head(x$subjects, 3), collapse = ", "), if (length(x$subjects) > 3) ", ..." else "", ")") else "", "\n", sep = "")
  cat("  contrasts: ", length(x$contrasts), if (length(x$contrasts)) paste0(" (", paste(head(x$contrasts, 3), collapse = ", "), if (length(x$contrasts) > 3) ", ..." else "", ")") else "", "\n", sep = "")
  ai <- lapply(names(assays(x)), assay_info)
  roles <- vapply(ai, function(a) a$role %||% "?", character(1))
  cat("  assays: ", paste(paste0(names(assays(x)), "[", roles, "]"), collapse = ", "), "\n", sep = "")
  fams <- names(x$metadata$map_families %||% list())
  if (length(fams)) cat("  map families: ", paste(fams, collapse = ", "), "\n", sep = "")
  if (!is.null(x$metadata$design_mats)) {
    for (i in seq_along(x$metadata$design_mats)) {
      dm <- x$metadata$design_mats[[i]]
      cols <- dm$columns %||% character()
      cat("  design[", i, "]: ", paste(cols, collapse = ", "), "\n", sep = "")
    }
  }
  invisible(x)
}

#' @export
explain.gds_plan <- function(x) {
  probe <- x$source$probe
  cat("GDS plan\n")
  cat("  adapter: ", x$source$adapter, "\n", sep = "")
  if (!is.null(probe)) {
    dims <- probe$dims
    cat("  source dims: ", paste(as.integer(dims), collapse = " x "), " [sample x subject x contrast]", "\n", sep = "")
    cat("  space: ", .space_brief(probe$space), "\n", sep = "")
    cat("  assays: ", paste(probe$assays, collapse = ", "), "\n", sep = "")
  }
  cat("  nodes: ", length(x$nodes), "\n", sep = "")
  if (length(x$nodes)) {
    for (i in seq_along(x$nodes)) {
      n <- x$nodes[[i]]
      summary <- switch(n$op,
        reduce = paste0("reduce:", n$method),
        map = paste0("map combine=", n$combine %||% "none"),
        mask_policy = paste0("mask:", n$policy$rule),
        subset_axis = "subset",
        align_to_group = paste0("align:", n$family_name %||% n$family$name %||% "(anonymous)"),
        write = paste0("write:", n$format),
        n$op
      )
      cat("    ", i, ". ", summary, "\n", sep = "")
    }
  }
  invisible(x)
}

#' Validate a GDS or plan
#'
#' @param x A `gds`, `gds_plan`, or `image_catalog`
#' @param ... Additional arguments passed to methods
#' @return TRUE if valid; otherwise errors with a descriptive message
#' @examples
#' g <- new_gds(list(beta = array(1:4, c(2, 2, 1)), var = array(1, c(2, 2, 1))),
#'              space_sample_labels(c("left", "right")), c("a", "b"), "task")
#' validate(g)
#' @export
validate <- function(x, ...) UseMethod("validate")

#' @export
validate.gds <- function(x, ...) {
  assays <- assays(x)
  .validate_gds_assays(assays)
  .validate_gds_dims(assays, x$subjects, x$contrasts)
  .validate_gds_space(x$space, dim(assays[[1L]])[1L])
  if (!is.null(x$col_data)) {
    rn <- rownames(x$col_data)
    if (is.null(rn) || !all(x$subjects %in% rn)) {
      stop("col_data must have rownames matching subjects", call. = FALSE)
    }
  }
  TRUE
}

#' @export
validate.gds_plan <- function(x, ...) {
  # Basic adapter + probe availability
  if (is.null(get_adapter(x$source$adapter))) stop("Unknown adapter: ", x$source$adapter, call. = FALSE)
  if (is.null(x$source$probe)) stop("Plan is missing probe metadata", call. = FALSE)
  # Check reduce nodes reference registered reducers
  for (n in x$nodes) {
    if (identical(n$op, "reduce")) {
      name <- n$method
      red <- get_reducer(.normalize_reducer_name(name))
      if (is.null(red)) stop("Unknown reducer: ", name, call. = FALSE)
    } else if (identical(n$op, "posthoc")) {
      if (is.null(get_posthoc(n$method))) stop("Unknown post-hoc method: ", n$method, call. = FALSE)
    } else if (identical(n$op, "map")) {
      if (is.null(n$target_space)) stop("Map node is missing target_space", call. = FALSE)
    } else if (identical(n$op, "write")) {
      if (!n$format %in% c("h5", "csv", "parquet", "nifti")) {
        stop("Unsupported write format: ", n$format, call. = FALSE)
      }
    }
  }
  TRUE
}

#' Explain a plan's operations in a tidy table
#'
#' @param plan A `gds_plan`
#' @param quiet Logical; if `TRUE`, suppress printing the summary table.
#' @return A data.frame with one row per node (printed unless `quiet = TRUE`
#'   and returned invisibly)
#' @examples
#' d <- data.frame(sample = "ROI", subject = c("a", "b"), contrast = "task",
#'                 beta = c(2, 4), var = c(1, 2))
#' p <- gds(d, format = "tabular")
#' explain_plan(reduce(p, "random"))
#' @export
explain_plan <- function(plan, quiet = FALSE) {
  plan <- as_plan(plan)
  rows <- lapply(seq_along(plan$nodes), function(i) {
    n <- plan$nodes[[i]]
    data.frame(
      index = i,
      op = n$op,
      summary = switch(n$op,
        reduce = paste0("method=", n$method),
        map = paste0("combine=", n$combine %||% "none"),
        mask_policy = paste0("rule=", n$policy$rule),
        subset_axis = "subset",
        align_to_group = paste0("family=", n$family_name %||% n$family$name %||% "(anonymous)"),
        write = paste0("format=", n$format),
        ""
      ),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) out <- data.frame(index = integer(), op = character(), summary = character())
  if (!isTRUE(quiet)) print(out)
  invisible(out)
}

#' Preview a small block through the plan
#'
#' Executes the plan with a small sample block to quickly inspect shapes or
#' values. If `assays` is provided, returns raw arrays from the adapter stage
#' (pre-operations); otherwise returns a realised GDS of the small block after
#' applying plan nodes. Preview skips all output writes.
#'
#' @param plan A `gds_plan` or object coercible via [as_plan()]
#' @param n Number of samples to preview (from start)
#' @param assays Optional assays to request as raw arrays
#'
#' @return Either a list of arrays (when `assays` provided) or a small `gds`
#' @examples
#' d <- data.frame(sample = "ROI", subject = c("a", "b"), contrast = "task",
#'                 beta = c(2, 4), var = c(1, 2))
#' p <- gds(d, format = "tabular")
#' target <- tempfile(fileext = ".csv")
#' preview(write_out(p, target, "csv"), n = 1)
#' stopifnot(!file.exists(target))
#' @export
preview <- function(plan, n = 3, assays = NULL) {
  plan <- as_plan(plan)
  # Even the sample-count fallback may execute the plan.
  plan$nodes <- Filter(function(node) node$op != "write", plan$nodes)
  n_total <- .preview_sample_count(plan)
  n <- min(as.integer(n), n_total)
  blk <- list(sample = seq_len(n))
  if (!is.null(assays)) {
    return(compute(plan, block = blk, assays = assays))
  }
  compute(plan, block = blk)
}

# Number of samples on the source axis, without a full compute when the probe
# or space already tells us. Falls back to a single-sample adapter read.
.preview_sample_count <- function(plan) {
  probe <- plan$source$probe
  n <- tryCatch(probe$dims[["sample"]], error = function(e) NULL)
  if (!is.null(n) && length(n) == 1L && !is.na(n)) return(as.integer(n))
  sp <- probe$space
  if (inherits(sp, c("space_sample_labels", "space_parcels")) && length(sp$labels)) {
    return(length(sp$labels))
  }
  if (inherits(sp, "space_voxel")) {
    if (identical(sp$storage, "packed") && !is.null(sp$mask_idx)) return(length(sp$mask_idx))
    if (!is.null(sp$dim)) return(as.integer(prod(sp$dim)))
  }
  if (!is.null(probe$mask_idx)) return(length(probe$mask_idx))
  if (length(probe$assays)) {
    arr <- compute(plan, assays = probe$assays[1L])
    if (is.list(arr) && !inherits(arr, "gds") && length(arr)) return(dim(arr[[1L]])[1L])
  }
  dim(assays(compute(plan))[[1L]])[1L]
}

