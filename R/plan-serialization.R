# Plan serialization ------------------------------------------------------

#' Save a plan to JSON
#'
#' Writes the plan's source binding, metadata, and operation nodes to a JSON
#' file. Dense matrices are stored as numeric data with
#' their dimensions. Sparse operators, map families and `map_linear` objects are stored as
#' explicit JSON coordinate data.
#' Function-valued components that cannot be represented faithfully, such as a
#' custom [MaskPolicy()] function or a covariance provider, cause an error at
#' save time rather than being silently dropped.
#' Source specifications and typed option inputs (for example, permutation-sign
#' matrices) use explicit JSON type envelopes. Unsupported classes and functions
#' are refused; re-apply them after loading.
#'
#' The file records a digest of the serialized plan, which [load_plan()]
#' verifies.
#'
#' @param plan Plan or object coercible via [as_plan()]
#' @param file Path to JSON file
#' @return Invisibly returns `file`, the path of the written JSON file. The
#'   file contains the plan's source, metadata, operation nodes and digest
#'   and can be restored with [load_plan()].
#' @name save_plan
#' @examples
#' d <- data.frame(sample = "ROI", subject = c("a", "b"), contrast = "task",
#'                 beta = c(2, 4), var = c(1, 2))
#' p <- gds(d, format = "tabular")
#' path <- tempfile(fileext = ".json")
#' save_plan(reduce(p, "fixed"), path)
#' explain_plan(load_plan(path))
#' @export
save_plan <- function(plan, file) {
  plan <- as_plan(plan)
  data <- list(
    source = list(
      adapter = plan$source$adapter,
      # Source specifications can be realised GDS objects (the memory adapter),
      # or carry typed adapter inputs such as NIfTI file sets.  JSON has no
      # representation for their classes, array dimensions, or attributes.
      source = .serialize_plan_value(plan$source$source, "source specification"),
      probe = .serialize_probe(plan$source$probe)
    ),
    meta = .serialize_plan_meta(plan$meta),
    nodes = lapply(plan$nodes, .serialize_node)
  )
  # Digest the plan exactly as it will be reconstructed from the file, so that
  # load_plan() can detect modification or corruption of the JSON.
  json <- jsonlite::toJSON(data, auto_unbox = TRUE, digits = NA, null = "null")
  reparsed <- .json_simplify(jsonlite::parse_json(json, simplifyVector = FALSE))
  data$digest <- digest_plan(.plan_from_json_data(reparsed))
  data$digest_version <- 2L
  jsonlite::write_json(data, file, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
  invisible(file)
}

#' Load a plan from JSON
#'
#' @section Security:
#' Current plan files use only JSON type envelopes and do not deserialize R
#' objects. Older files can contain ASCII R serializations for map families and
#' are refused by default. To open a known-safe legacy file, set `trusted = TRUE`.
#'
#' @param file JSON file produced by [save_plan]
#' @param trusted Allow legacy R-serialized map payloads. This may execute code
#'   embedded in a crafted legacy file; use only for a trusted file.
#' @return A `gds_plan`. A warning is issued when the digest stored in the file
#'   does not match the reconstructed plan (e.g. the file was edited).
#' @examples
#' d <- data.frame(sample = "ROI", subject = c("a", "b"), contrast = "task",
#'                 beta = c(2, 4), var = c(1, 2))
#' p <- gds(d, format = "tabular")
#' path <- tempfile(fileext = ".json")
#' save_plan(reduce(p, "fixed"), path)
#' assay(compute(load_plan(path)), "beta_g")
#' @export
load_plan <- function(file, trusted = FALSE) {
  data <- .json_simplify(jsonlite::read_json(file, simplifyVector = FALSE))
  digest_version <- data$digest_version %||% NULL
  if (!is.null(digest_version) &&
      (!is.numeric(digest_version) || length(digest_version) != 1L ||
        !is.finite(digest_version) || digest_version != 2L)) {
    stop("Unsupported plan digest version; refusing to load an unknown plan format.", call. = FALSE)
  }
  plan <- .plan_from_json_data(data, trusted = trusted)
  stored <- data$digest %||% NULL
  if (!is.null(stored)) {
    actual <- if (is.null(digest_version)) {
      unique(c(.legacy_digest_plan(plan, include_tables = FALSE),
        .legacy_digest_plan(plan, include_tables = TRUE)))
    } else digest_plan(plan)
    if (!as.character(stored) %in% actual) {
      warning(
        "Plan digest mismatch in '", file, "': stored ", stored, ", recomputed ", actual[[1L]],
        ". The file may have been modified or written by an incompatible version.",
        call. = FALSE
      )
    }
  }
  plan
}

.plan_from_json_data <- function(data, trusted = FALSE) {
  src <- gds_source(
    data$source$adapter,
    .deserialize_plan_value(data$source$source, trusted = trusted),
    probe_result = .deserialize_probe(data$source$probe %||% NULL, trusted = trusted)
  )
  plan <- gds_plan(src, meta = .deserialize_plan_meta(data$meta %||% list(), trusted = trusted))
  plan$nodes <- lapply(data$nodes %||% list(), .deserialize_node, trusted = trusted)
  plan <- .ensure_plan_node_ids(plan)
  if (!is.null(src$probe$dims)) {
    plan$metadata <- list(dims = src$probe$dims)
  }
  plan
}

# Explicit type tags preserve array layout, class and missing values. Refuse
# callbacks because an ambient R environment cannot be reproduced from JSON.
.plan_value_has_function <- function(x) {
  if (is.function(x)) return(TRUE)
  # Bypass class-specific indexing (e.g. numeric_version returns itself).
  if (!is.list(x)) return(FALSE)
  any(vapply(unclass(x), .plan_value_has_function, logical(1)))
}

.serialize_plan_value <- function(x, what) {
  if (.plan_value_has_function(x)) {
    stop(
      "save_plan() cannot serialize ", what,
      " containing a function; supply concrete data or re-apply it after load_plan().",
      call. = FALSE
    )
  }
  if (is.null(x)) return(list(`__fmrigds_type__` = "null"))
  if (inherits(x, "gds")) return(.serialize_realised_gds(x, what))
  if (is.data.frame(x)) return(list(`__fmrigds_type__` = "data_frame", value = .serialize_data_frame(x)))
  if (inherits(x, "POSIXct")) {
    return(list(`__fmrigds_type__` = "timestamp", seconds = as.numeric(x),
                zone = attr(x, "tzone", exact = TRUE)))
  }
  if (inherits(x, "numeric_version")) {
    return(list(`__fmrigds_type__` = "numeric_version", value = as.character(x)))
  }
  if (is.factor(x)) {
    return(list(`__fmrigds_type__` = "factor", levels = levels(x), ordered = is.ordered(x),
      data = .serialize_plan_value(as.character(x), what),
      contrasts = .serialize_plan_value(attr(x, "contrasts", exact = TRUE), what)))
  }
  if (is.atomic(x) && !is.object(x)) return(.serialize_atomic_value(x, what))
  if (is.list(x) && identical(class(x), "list")) {
    return(list(`__fmrigds_type__` = "list", names = names(x),
      values = lapply(x, .serialize_plan_value, what = what)))
  }
  stop("save_plan() cannot serialize ", what, " of class ", paste(class(x), collapse = "/"),
    "; only plain vectors, arrays, matrices, factors, lists, and realised gds objects are supported.", call. = FALSE)
}

.serialize_atomic_value <- function(x, what) {
  type <- if (is.logical(x)) "logical" else if (is.integer(x)) "integer" else if (is.double(x)) "double" else if (is.character(x)) "character" else NULL
  if (is.null(type) || is.raw(x) || is.complex(x)) stop("save_plan() cannot serialize ", what, " of type ", typeof(x), call. = FALSE)
  missing <- as.vector(is.na(x)); data <- as.vector(unclass(x))
  if (any(missing)) data[missing] <- switch(type, logical = FALSE, integer = 0L, double = 0, character = "")
  out <- list(`__fmrigds_type__` = "atomic", storage = type, data = unname(data))
  if (any(missing)) out$missing <- missing
  if (!is.null(dim(x))) {
    out$dim <- as.integer(dim(x)); out$dimnames <- lapply(dimnames(x), unname)
  } else if (!is.null(names(x))) out$names <- names(x)
  out
}

.deserialize_plan_value <- function(x, trusted = FALSE) {
  if (is.list(x) && !is.null(x[["__r_serialized__"]])) {
    stop("Legacy R-serialized source and option payloads are unsupported; recreate the plan with a current fmrigds version.", call. = FALSE)
  }
  tag <- if (is.list(x)) x[["__fmrigds_type__"]] %||% NULL else NULL
  if (is.null(tag)) {
    if (is.list(x)) return(lapply(x, .deserialize_plan_value, trusted = trusted))
    return(x)
  }
  if (identical(tag, "null")) return(NULL)
  if (identical(tag, "data_frame")) return(.deserialize_data_frame(x$value, trusted))
  if (identical(tag, "timestamp")) {
    return(structure(as.numeric(x$seconds), class = c("POSIXct", "POSIXt"), tzone = x$zone))
  }
  if (identical(tag, "numeric_version")) return(numeric_version(as.character(x$value)))
  if (identical(tag, "list")) {
    out <- lapply(x$values %||% list(), .deserialize_plan_value, trusted = trusted)
    names(out) <- x$names %||% NULL
    return(out)
  }
  if (identical(tag, "atomic")) {
    out <- switch(x$storage, logical = as.logical(unlist(x$data, use.names = FALSE)),
      integer = as.integer(unlist(x$data, use.names = FALSE)),
      double = as.numeric(unlist(x$data, use.names = FALSE)),
      character = as.character(unlist(x$data, use.names = FALSE)),
      stop("Unknown atomic storage in plan JSON", call. = FALSE))
    missing <- as.logical(unlist(x$missing %||% logical(), use.names = FALSE))
    if (length(missing)) {
      if (length(missing) != length(out) || anyNA(missing)) stop("Invalid missingness mask in plan JSON.")
      out[missing] <- NA
    }
    if (!is.null(x$dim)) {
      dim(out) <- as.integer(unlist(x$dim, use.names = FALSE))
      dn <- x$dimnames %||% NULL
      if (length(dn)) dimnames(out) <- lapply(dn, function(v) {
        if (!is.null(v)) as.character(unlist(v, use.names = FALSE))
      })
    } else names(out) <- x$names %||% NULL
    return(out)
  }
  if (identical(tag, "factor")) {
    out <- factor(.deserialize_plan_value(x$data, trusted),
                  levels = as.character(unlist(x$levels, use.names = FALSE)),
                  ordered = isTRUE(x$ordered))
    ct <- .deserialize_plan_value(x$contrasts, trusted)
    if (!is.null(ct)) attr(out, "contrasts") <- ct
    return(out)
  }
  if (identical(tag, "gds")) return(.deserialize_realised_gds(x, trusted))
  stop("Unknown typed plan JSON payload", call. = FALSE)
}

.serialize_realised_gds <- function(x, what) {
  list(`__fmrigds_type__` = "gds", assays = .serialize_plan_value(x$assays, what),
    space = .serialize_space(x$space), subjects = .serialize_plan_value(x$subjects, what),
    contrasts = .serialize_plan_value(x$contrasts, what),
    col_data = .serialize_data_frame(x$col_data), row_data = .serialize_data_frame(x$row_data),
    metadata = .serialize_plan_value(x$metadata, what))
}
.deserialize_realised_gds <- function(x, trusted) {
  new_gds(.deserialize_plan_value(x$assays, trusted), .deserialize_space(x$space),
    .deserialize_plan_value(x$subjects, trusted), .deserialize_plan_value(x$contrasts, trusted),
    col_data = .deserialize_data_frame(x$col_data), row_data = .deserialize_data_frame(x$row_data),
    metadata = .deserialize_plan_value(x$metadata, trusted))
}

# JSON arrays are read back as lists (simplifyVector = FALSE keeps the nested
# structure intact); collapse unnamed lists of same-typed scalars back into
# atomic vectors so that e.g. subset(contrast = c("a", "b")) round-trips.
.json_simplify <- function(x) {
  if (!is.list(x)) return(x)
  if (length(x)) {
    nms <- names(x)
    x <- lapply(x, .json_simplify)
    names(x) <- nms
  }
  if (length(x) && is.null(names(x))) {
    scalar <- vapply(x, function(e) is.atomic(e) && length(e) == 1L, logical(1))
    if (all(scalar)) {
      types <- unique(vapply(x, function(e) if (is.numeric(e)) "numeric" else class(e)[1L], character(1)))
      if (length(types) == 1L) return(unlist(x, use.names = FALSE))
    }
  }
  x
}

.matrix_to_json <- function(m) {
  m <- as.matrix(m)
  list(nrow = nrow(m), ncol = ncol(m), data = as.numeric(m))
}

.matrix_from_json <- function(x) {
  if (is.matrix(x)) return(x)
  if (is.list(x) && !is.null(x$nrow) && !is.null(x$ncol)) {
    return(matrix(
      as.numeric(unlist(x$data, use.names = FALSE)),
      nrow = as.integer(x$nrow),
      ncol = as.integer(x$ncol)
    ))
  }
  # Legacy format: list of rows
  if (is.atomic(x)) return(matrix(as.numeric(x), nrow = 1L))
  rows <- lapply(x, function(row) as.numeric(unlist(row, use.names = FALSE)))
  do.call(rbind, rows)
}

.serialize_map_object <- function(x) {
  if (is.matrix(x) || inherits(x, "denseMatrix")) return(list(kind = "matrix", value = .matrix_to_json(x)))
  if (inherits(x, "sparseMatrix")) {
    # Expand implicit unit diagonals and symmetric triangles before exporting
    # coordinates, otherwise the JSON loses entries.
    y <- methods::as(methods::as(methods::as(x, "generalMatrix"), "dMatrix"), "TsparseMatrix")
    return(list(kind = "sparse", nrow = nrow(y), ncol = ncol(y), i = as.integer(y@i) + 1L, j = as.integer(y@j) + 1L, x = as.numeric(y@x)))
  }
  if (inherits(x, "map_linear")) {
    return(list(
      kind = "map_linear", name = x$name,
      from = .serialize_space(x$from), to = .serialize_space(x$to),
      operator = .serialize_map_object(x$operator),
      by_subject = lapply(x$by_subject %||% list(), .serialize_map_object),
      traits = .serialize_plan_value(x$traits, "map traits"),
      uncertainty = .serialize_uncertainty(x$uncertainty)
    ))
  }
  stop("save_plan() cannot serialize map of class ", paste(class(x), collapse = "/"), call. = FALSE)
}

.deserialize_map_object <- function(x, trusted = FALSE) {
  if (!is.null(x$serialized)) {
    stop("Legacy R-serialized map payloads are unsupported; recreate the plan with a current fmrigds version.", call. = FALSE)
  }
  # Dense operators in unversioned plans were stored under "matrix".
  if (!is.null(x[["matrix"]])) return(.matrix_from_json(x[["matrix"]]))
  if (identical(x$kind, "matrix")) return(.matrix_from_json(x$value))
  if (identical(x$kind, "sparse")) {
    return(Matrix::sparseMatrix(
      i = as.integer(unlist(x$i, use.names = FALSE)),
      j = as.integer(unlist(x$j, use.names = FALSE)),
      x = as.numeric(unlist(x$x, use.names = FALSE)),
      dims = c(as.integer(x$nrow), as.integer(x$ncol))
    ))
  }
  if (identical(x$kind, "map_linear")) {
    by_subject <- if (length(x$by_subject)) {
      lapply(x$by_subject, .deserialize_map_object, trusted = trusted)
    }
    return(map_linear(
      .deserialize_space(x$from), .deserialize_space(x$to),
      .deserialize_map_object(x$operator, trusted), by_subject = by_subject,
      traits = .deserialize_plan_value(x$traits, trusted),
      uncertainty = .deserialize_uncertainty(x$uncertainty), name = x$name
    ))
  }
  stop("Cannot deserialize map JSON", call. = FALSE)
}

.serialize_node <- function(node) {
  node_id <- node$node_id %||% NULL
  node$node_id <- NULL
  finish <- function(out) {
    if (!is.null(node_id)) out$node_id <- node_id
    out
  }
  op <- node$op
  if (op == "subset_axis") {
    out <- list(op = op)
    for (axis in c("sample", "subject", "contrast")) {
      val <- node[[axis]] %||% NULL
      if (!is.null(val)) {
        out[[axis]] <- if (length(val) == 0L) {
          list(kind = "empty_subset", mode = typeof(val))
        } else {
          val
        }
      }
    }
    return(finish(out))
  }
  if (op == "derive") {
    if ("options" %in% names(node)) {
      node$options <- .serialize_plan_value(node$options %||% list(), "derive options")
    }
    return(finish(node))
  }
  if (op == "map") {
    node$map <- .serialize_map_object(node$map)
    node$uncertainty <- .serialize_uncertainty(node$uncertainty)
    node$target_space <- .serialize_space(node$target_space)
    return(finish(node))
  }
  if (op == "align_to_group") {
    fam_name <- node$family_name %||% node$family$name %||% NA_character_
    fam_type <- node$family$type %||% node$type %||% NA_character_
    return(finish(list(op = op, family_name = fam_name, type = fam_type)))
  }
  if (op == "mask_policy") {
    policy <- node$policy
    if (!inherits(policy, "gds_mask_policy")) {
      stop("save_plan() cannot serialize fused/multiple mask policies in one node", call. = FALSE)
    }
    if (!is.null(policy$custom) || identical(policy$rule, "custom")) {
      stop(
        "save_plan() cannot serialize MaskPolicy(rule = \"custom\") because its `custom` ",
        "function cannot be stored in JSON; re-apply the custom mask after load_plan().",
        call. = FALSE
      )
    }
    return(finish(list(op = op, scope = policy$scope, rule = policy$rule, threshold = policy$threshold)))
  }
  if (op == "reduce") {
    return(finish(list(
      op = op,
      method = node$method,
      weights = node$weights,
      by = node$by,
      options = .serialize_plan_value(node$options %||% list(), "reduce options"),
      formula = node$formula %||% NULL
    )))
  }
  if (op == "posthoc") {
    return(finish(list(op = op, method = node$method,
      options = .serialize_plan_value(node$options %||% list(), "posthoc options"))))
  }
  if (op == "write") {
    return(finish(list(op = op, path = node$path, format = node$format,
      options = .serialize_plan_value(node$options %||% list(), "write options"))))
  }
  finish(node)
}

.deserialize_node <- function(node, trusted = FALSE) {
  node_id <- node$node_id %||% NULL
  node$node_id <- NULL
  finish <- function(out) {
    if (!is.null(node_id)) out$node_id <- as.character(node_id)
    out
  }
  op <- node$op
  if (op == "subset_axis") {
    args <- node[names(node) != "op"]
    args <- lapply(args, function(x) {
      if (is.list(x) && identical(x$kind, "empty_subset")) {
        return(switch(x$mode %||% "integer",
          character = character(0),
          logical = logical(0),
          double = numeric(0),
          integer(0)
        ))
      }
      if (.is_empty_json_field(x)) NULL else x
    })
    return(finish(do.call(op_subset_axis, args)))
  }
  if (op == "derive") {
    if ("options" %in% names(node)) node$options <- .deserialize_plan_value(node$options, trusted)
    return(finish(do.call(op_derive, node[names(node) != "op"])))
  }
  if (op == "map" && !is.null(node$map)) {
    map <- .deserialize_map_object(node$map, trusted)
    uncertainty <- .deserialize_uncertainty(node$uncertainty)
    target_space <- .deserialize_space(node$target_space)
    combine <- if (.is_empty_json_field(node$combine)) NULL else as.character(node$combine)
    return(finish(op_map(target_space, map, uncertainty, combine)))
  }
  if (op == "reduce") {
    formula <- node$formula %||% NULL
    if (.is_empty_json_field(formula)) formula <- NULL
    return(finish(op_reduce(
      node$method,
      node$weights,
      node$by,
      .deserialize_plan_value(node$options %||% list(), trusted),
      formula = formula
    )))
  }
  if (op == "mask_policy") return(finish(op_mask_policy(MaskPolicy(scope = node$scope %||% "group", rule = node$rule %||% "intersection", threshold = node$threshold %||% 0.95))))
  if (op == "align_to_group") return(finish(op_align_to_group(family = NULL, family_name = node$family_name)))
  if (op == "posthoc") return(finish(list(op = "posthoc", method = node$method,
    options = .deserialize_plan_value(node$options %||% list(), trusted))))
  if (op == "write") return(finish(op_write(path = node$path, format = node$format,
    options = .deserialize_plan_value(node$options %||% list(), trusted))))
  stop("Cannot deserialize node of type ", op, call. = FALSE)
}

.serialize_uncertainty <- function(x) {
  if (!inherits(x, "gds_uncertainty_rule")) return(x)
  if (!is.null(x$cov_provider) || !is.null(x$kernel)) {
    stop("save_plan() cannot serialize uncertainty rules with function-valued providers", call. = FALSE)
  }
  list(mode = x$mode, df_rule = x$df_rule)
}

.deserialize_uncertainty <- function(x) {
  if (is.null(x)) return(UncertaintyRule("independent"))
  UncertaintyRule(
    mode = x$mode %||% "independent",
    df_rule = x$df_rule
  )
}

.serialize_space <- function(x) {
  if (is.null(x) || is.character(x)) return(x)
  if (inherits(x, "space_sample_labels")) {
    return(list(kind = "space_sample_labels", labels = x$labels))
  }
  if (inherits(x, "space_parcels")) {
    lookup_ser <- if (is.data.frame(x$lookup)) {
      list(kind = "data_frame", value = .serialize_data_frame(x$lookup))
    } else {
      x$lookup %||% NULL
    }
    return(list(kind = "space_parcels", labels = x$labels, lookup = lookup_ser))
  }
  if (inherits(x, "space_voxel")) {
    return(list(
      kind = "space_voxel",
      dim = as.integer(x$dim),
      affine = if (is.null(x$affine)) NULL else .matrix_to_json(unclass(x$affine)),
      mask_idx = x$mask_idx %||% NULL,
      storage = x$storage %||% "dense",
      template_id = x$template_id %||% NULL
    ))
  }
  stop("save_plan() cannot serialize target_space of class ", paste(class(x), collapse = "/"), call. = FALSE)
}

.deserialize_space <- function(x) {
  if (is.null(x) || is.character(x)) return(x)
  kind <- x$kind %||% NULL
  if (identical(kind, "space_sample_labels")) {
    return(space_sample_labels(as.character(unlist(x$labels, use.names = FALSE))))
  }
  if (identical(kind, "space_parcels")) {
    lookup <- x$lookup %||% NULL
    if (is.list(lookup) && identical(lookup$kind, "data_frame")) {
      lookup <- .deserialize_data_frame(lookup$value)
    }
    return(space_parcels(as.character(unlist(x$labels, use.names = FALSE)), lookup = lookup))
  }
  if (identical(kind, "space_voxel")) {
    affine <- if (is.list(x$affine) && !is.null(x$affine$nrow)) .matrix_from_json(x$affine) else .json_to_matrix(x$affine, ncol = 4L)
    return(space_voxel(
      dim = as.integer(unlist(x$dim, use.names = FALSE)),
      affine = affine,
      mask_idx = if (is.null(x$mask_idx)) NULL else as.integer(unlist(x$mask_idx, use.names = FALSE)),
      storage = x$storage %||% "dense",
      template_id = x$template_id %||% NULL
    ))
  }
  stop("Cannot deserialize target_space of kind ", kind %||% "<missing>", call. = FALSE)
}

.json_to_matrix <- function(x, ncol) {
  if (is.matrix(x)) return(x)
  if (is.atomic(x)) return(matrix(as.numeric(x), ncol = ncol, byrow = TRUE))
  rows <- lapply(x, function(row) as.numeric(unlist(row, use.names = FALSE)))
  do.call(rbind, rows)
}

.is_empty_json_field <- function(x) {
  is.null(x) || (is.list(x) && !length(x))
}

.serialize_data_frame <- function(x) {
  if (is.null(x)) return(NULL)
  stopifnot(is.data.frame(x))
  cols <- lapply(names(x), function(nm) {
    column <- x[[nm]]
    prepared <- .prepare_col_data_column(column)
    missing <- is.na(prepared$data)
    data <- unname(prepared$data)
    if (any(missing)) {
      if (is.character(data)) data[missing] <- ""
      else if (is.logical(data)) data[missing] <- FALSE
      else data[missing] <- 0
    }
    out <- list(name = nm, type = prepared$type, data = data)
    if (any(missing)) out$missing <- unname(missing)
    if (is.factor(column)) {
      out$type <- "factor"
      out$levels <- levels(column)
      out$ordered <- is.ordered(column)
      contrast <- attr(column, "contrasts", exact = TRUE)
      if (!is.null(contrast)) {
        out$contrasts <- .serialize_plan_value(contrast, paste0("factor contrasts for `", nm, "`"))
      }
    }
    out
  })
  list(
    nrow = nrow(x),
    row_names = if (.row_names_info(x, 1L) < 0L) NULL else rownames(x),
    columns = cols
  )
}

.deserialize_data_frame <- function(x, trusted = FALSE) {
  if (is.null(x) || !length(x)) return(NULL)
  nrow_x <- as.integer(unlist(x$nrow %||% 0L, use.names = FALSE))
  row_names <- x$row_names %||% NULL
  if (!is.null(row_names)) {
    row_names <- as.character(unlist(row_names, use.names = FALSE))
  }

  cols <- x$columns %||% list()
  if (!length(cols)) {
    out <- data.frame(row.names = if (length(row_names)) row_names else seq_len(nrow_x))
    return(out)
  }

  values <- setNames(vector("list", length(cols)), vapply(cols, function(col) col$name %||% col[["name"]], character(1L)))
  for (col in cols) {
    nm <- col$name %||% col[["name"]]
    type <- col$type %||% col[["type"]] %||% "character"
    data <- col$data %||% col[["data"]] %||% list()
    vec <- switch(type,
      logical = as.logical(unlist(data, use.names = FALSE)),
      integer = as.integer(unlist(data, use.names = FALSE)),
      numeric = as.numeric(unlist(data, use.names = FALSE)),
      factor = {
        levels <- as.character(unlist(col$levels %||% character(), use.names = FALSE))
        out <- factor(as.character(unlist(data, use.names = FALSE)), levels = levels,
          ordered = isTRUE(col$ordered))
        contrast <- .deserialize_plan_value(col$contrasts %||% NULL, trusted)
        if (!is.null(contrast)) attr(out, "contrasts") <- contrast
        out
      },
      character = as.character(unlist(data, use.names = FALSE)),
      as.character(unlist(data, use.names = FALSE))
    )
    missing <- col$missing %||% NULL
    if (!is.null(missing)) {
      missing <- as.logical(unlist(missing, use.names = FALSE))
      if (length(missing) == length(vec)) vec[missing] <- NA
    }
    values[[nm]] <- vec
  }

  out <- as.data.frame(values, check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(row_names)) {
    rownames(out) <- row_names
  }
  out
}

.serialize_map_families <- function(maps) {
  if (is.null(maps) || !length(maps)) return(list())
  lapply(maps, function(x) {
    if (!inherits(x, "gds_map_family")) stop("save_plan() only supports MapFamily objects in map_families", call. = FALSE)
    list(kind = "map_family", name = x$name, from = .serialize_space(x$from), to = .serialize_space(x$to), type = x$type,
      by_subject = lapply(x$by_subject, .serialize_map_object), traits = .serialize_plan_value(x$traits, "map traits"), uncertainty = .serialize_uncertainty(x$uncertainty))
  })
}

.deserialize_map_families <- function(maps, trusted = FALSE) {
  if (is.null(maps) || !length(maps)) return(list())
  out <- lapply(maps, function(x) {
    if (is.list(x) && identical(x$kind, "map_family")) return(MapFamily(x$name, .deserialize_space(x$from), .deserialize_space(x$to), type = x$type,
      by_subject = lapply(x$by_subject %||% list(), .deserialize_map_object, trusted = trusted),
      traits = .deserialize_plan_value(x$traits, trusted), uncertainty = .deserialize_uncertainty(x$uncertainty)))
    if (!isTRUE(trusted)) stop("Legacy R-serialized map family refused; rerun load_plan(..., trusted = TRUE) only for a trusted file.", call. = FALSE)
    .deserialize_map_family_lines(as.character(unlist(x, use.names = FALSE)))
  })
  names(out) <- names(maps)
  out
}

.serialize_probe <- function(probe) {
  if (is.null(probe) || !length(probe)) return(NULL)
  list(
    assays = probe$assays %||% NULL,
    dims = unclass(probe$dims %||% NULL),
    subjects = probe$subjects %||% NULL,
    contrasts = probe$contrasts %||% NULL,
    space = .serialize_space(probe$space %||% NULL),
    maps = .serialize_map_families(probe$maps %||% list()),
    metadata = tryCatch(
      list(kind = "typed_metadata", value = .serialize_plan_value(probe$metadata %||% list(), "probe metadata")),
      error = function(e) .serialize_metadata(probe$metadata %||% list())
    ),
    columns = probe$columns %||% list(),
    col_data = .serialize_data_frame(probe$col_data %||% NULL),
    row_data = .serialize_data_frame(probe$row_data %||% NULL),
    contrast_data = .serialize_data_frame(probe$contrast_data %||% NULL),
    mask_idx = probe$mask_idx %||% NULL,
    spatial_dim = probe$spatial_dim %||% NULL,
    n_contrasts = probe$n_contrasts %||% NULL,
    source_ndim = probe$source_ndim %||% NULL
  )
}

.deserialize_probe <- function(probe, trusted = FALSE) {
  if (is.null(probe) || !length(probe)) return(NULL)
  dims <- probe$dims %||% NULL
  dims <- if (is.null(dims)) NULL else {
    vals <- as.integer(unlist(dims, use.names = TRUE))
    if (!length(vals)) {
      NULL
    } else {
    sample_n <- if ("sample" %in% names(vals)) vals[["sample"]] else vals[[1L]]
    subject_n <- if ("subject" %in% names(vals)) vals[["subject"]] else vals[[2L]]
    contrast_n <- if ("contrast" %in% names(vals)) vals[["contrast"]] else vals[[3L]]
    gds_dims(
      sample = sample_n,
      subject = subject_n,
      contrast = contrast_n
    )
    }
  }
  list(
    assays = if (is.null(probe$assays)) NULL else as.character(unlist(probe$assays, use.names = FALSE)),
    dims = dims,
    subjects = if (is.null(probe$subjects)) NULL else as.character(unlist(probe$subjects, use.names = FALSE)),
    contrasts = if (is.null(probe$contrasts)) NULL else as.character(unlist(probe$contrasts, use.names = FALSE)),
    space = .deserialize_space(probe$space %||% NULL),
    maps = .deserialize_map_families(probe$maps %||% list(), trusted),
    metadata = if (is.list(probe$metadata) && identical(probe$metadata$kind, "typed_metadata")) {
      .deserialize_plan_value(probe$metadata$value, trusted)
    } else {
      probe$metadata %||% list()
    },
    columns = probe$columns %||% list(),
    col_data = .deserialize_data_frame(probe$col_data %||% NULL, trusted),
    row_data = .deserialize_data_frame(probe$row_data %||% NULL, trusted),
    contrast_data = .deserialize_data_frame(probe$contrast_data %||% NULL, trusted),
    mask_idx = if (is.null(probe$mask_idx)) NULL else as.integer(unlist(probe$mask_idx, use.names = FALSE)),
    spatial_dim = if (is.null(probe$spatial_dim)) NULL else as.integer(unlist(probe$spatial_dim, use.names = FALSE)),
    n_contrasts = if (is.null(probe$n_contrasts)) NULL else as.integer(unlist(probe$n_contrasts, use.names = FALSE)),
    source_ndim = if (is.null(probe$source_ndim)) NULL else as.integer(unlist(probe$source_ndim, use.names = FALSE))
  )
}

.serialize_plan_meta <- function(meta) {
  if (is.null(meta)) return(list())
  out <- meta
  if ("adapter_columns" %in% names(out)) {
    out$adapter_columns <- .serialize_plan_value(out$adapter_columns, "adapter column specification")
  }
  if (length(out$map_families)) out$map_families <- .serialize_map_families(out$map_families)
  for (nm in names(out)) {
    el <- out[[nm]]
    if (is.matrix(el) || inherits(el, "Matrix")) {
      dn <- dimnames(el) %||% list(NULL, NULL)
      out[[nm]] <- c(
        list(`__matrix__` = TRUE),
        .matrix_to_json(el),
        list(rownames = dn[[1L]] %||% character(), colnames = dn[[2L]] %||% character())
      )
    }
  }
  if ("col_data" %in% names(out)) out$col_data <- .serialize_data_frame(out$col_data)
  if ("row_data" %in% names(out)) out$row_data <- .serialize_data_frame(out$row_data)
  if ("contrast_data" %in% names(out)) out$contrast_data <- .serialize_data_frame(out$contrast_data)
  out
}

.deserialize_plan_meta <- function(meta, trusted = FALSE) {
  if (is.null(meta)) return(list())
  out <- meta
  if ("adapter_columns" %in% names(out)) {
    out$adapter_columns <- .deserialize_plan_value(out$adapter_columns, trusted)
  }
  if (length(out$map_families)) out$map_families <- .deserialize_map_families(out$map_families, trusted)
  for (nm in names(out)) {
    el <- out[[nm]]
    if (is.list(el) && isTRUE(el[["__matrix__"]])) {
      m <- .matrix_from_json(el)
      rn <- as.character(unlist(el$rownames, use.names = FALSE))
      cn <- as.character(unlist(el$colnames, use.names = FALSE))
      if (length(rn) == nrow(m)) rownames(m) <- rn
      if (length(cn) == ncol(m)) colnames(m) <- cn
      out[[nm]] <- m
    }
  }
  if ("col_data" %in% names(out)) out$col_data <- .deserialize_data_frame(out$col_data, trusted)
  if ("row_data" %in% names(out)) out$row_data <- .deserialize_data_frame(out$row_data, trusted)
  if ("contrast_data" %in% names(out)) out$contrast_data <- .deserialize_data_frame(out$contrast_data, trusted)
  out
}
