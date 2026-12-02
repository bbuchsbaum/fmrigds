# Plan serialization ------------------------------------------------------

#' Save a plan to JSON
#'
#' Writes the plan's source binding, metadata, and operation nodes to a JSON
#' file. Dense matrices are stored as numeric data with
#' their dimensions. Sparse operators, map families and `map_linear` objects are stored as ASCII
#' R serializations (the same encoding used for alignments in GDS HDF5 stores).
#' Function-valued components that cannot be represented faithfully, such as a
#' custom [MaskPolicy()] function or a covariance provider, cause an error at
#' save time rather than being silently dropped.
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
#' @export
save_plan <- function(plan, file) {
  plan <- as_plan(plan)
  data <- list(
    source = list(
      adapter = plan$source$adapter,
      source = plan$source$source,
      probe = .serialize_probe(plan$source$probe)
    ),
    meta = .serialize_plan_meta(plan$meta),
    nodes = lapply(plan$nodes, .serialize_node)
  )
  # Digest the plan exactly as it will be reconstructed from the file, so that
  # load_plan() can detect modification or corruption of the JSON.
  json <- jsonlite::toJSON(data, auto_unbox = TRUE, digits = NA)
  reparsed <- .json_simplify(jsonlite::parse_json(json, simplifyVector = FALSE))
  data$digest <- digest_plan(.plan_from_json_data(reparsed))
  jsonlite::write_json(data, file, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  invisible(file)
}

#' Load a plan from JSON
#'
#' @section Security:
#' Sparse operators, map families and `map_linear` objects are restored with
#' [base::unserialize()], which can execute arbitrary code embedded in a
#' crafted file. Only call `load_plan()` on files you created or otherwise
#' trust.
#'
#' @param file JSON file produced by [save_plan]
#' @return A `gds_plan`. A warning is issued when the digest stored in the file
#'   does not match the reconstructed plan (e.g. the file was edited).
#' @export
load_plan <- function(file) {
  data <- .json_simplify(jsonlite::read_json(file, simplifyVector = FALSE))
  plan <- .plan_from_json_data(data)
  stored <- data$digest %||% NULL
  if (!is.null(stored)) {
    actual <- digest_plan(plan)
    if (!identical(as.character(stored), actual)) {
      warning(
        "Plan digest mismatch in '", file, "': stored ", stored, ", recomputed ", actual,
        ". The file may have been modified or written by an incompatible version.",
        call. = FALSE
      )
    }
  }
  plan
}

.plan_from_json_data <- function(data) {
  src <- gds_source(
    data$source$adapter,
    data$source$source,
    probe_result = .deserialize_probe(data$source$probe %||% NULL)
  )
  plan <- gds_plan(src, meta = .deserialize_plan_meta(data$meta %||% list()))
  plan$nodes <- lapply(data$nodes %||% list(), .deserialize_node)
  plan <- .ensure_plan_node_ids(plan)
  if (!is.null(src$probe$dims)) {
    plan$metadata <- list(dims = src$probe$dims)
  }
  plan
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
    if (!.is_empty_json_field(node$sample %||% NULL)) out$sample <- node$sample
    if (!.is_empty_json_field(node$subject %||% NULL)) out$subject <- node$subject
    if (!.is_empty_json_field(node$contrast %||% NULL)) out$contrast <- node$contrast
    return(finish(out))
  }
  if (op == "derive") {
    return(finish(node))
  }
  if (op == "map") {
    if (is.matrix(node$map) || inherits(node$map, "denseMatrix")) {
      node$map <- list(matrix = .matrix_to_json(node$map))
    } else if (inherits(node$map, "gds_map") || inherits(node$map, "sparseMatrix")) {
      node$map <- list(serialized = .serialize_map_family_lines(node$map))
    } else {
      stop("save_plan() cannot serialize map of class ", paste(class(node$map), collapse = "/"), call. = FALSE)
    }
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
      options = node$options %||% list(),
      formula = node$formula %||% NULL
    )))
  }
  if (op == "posthoc") {
    return(finish(list(op = op, method = node$method, options = node$options %||% list())))
  }
  if (op == "write") {
    return(finish(list(op = op, path = node$path, format = node$format, options = node$options %||% list())))
  }
  finish(node)
}

.deserialize_node <- function(node) {
  node_id <- node$node_id %||% NULL
  node$node_id <- NULL
  finish <- function(out) {
    if (!is.null(node_id)) out$node_id <- as.character(node_id)
    out
  }
  op <- node$op
  if (op == "subset_axis") {
    args <- node[names(node) != "op"]
    args <- lapply(args, function(x) if (.is_empty_json_field(x)) NULL else x)
    return(finish(do.call(op_subset_axis, args)))
  }
  if (op == "derive") return(finish(do.call(op_derive, node[names(node) != "op"])))
  if (op == "map" && (!is.null(node$map$matrix) || !is.null(node$map$serialized))) {
    map <- if (!is.null(node$map$serialized)) {
      .deserialize_map_family_lines(as.character(unlist(node$map$serialized, use.names = FALSE)))
    } else {
      .matrix_from_json(node$map$matrix)
    }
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
      node$options %||% list(),
      formula = formula
    )))
  }
  if (op == "mask_policy") return(finish(op_mask_policy(MaskPolicy(scope = node$scope %||% "group", rule = node$rule %||% "intersection", threshold = node$threshold %||% 0.95))))
  if (op == "align_to_group") return(finish(op_align_to_group(family = NULL, family_name = node$family_name)))
  if (op == "posthoc") return(finish(list(op = "posthoc", method = node$method, options = node$options %||% list())))
  if (op == "write") return(finish(op_write(path = node$path, format = node$format, options = node$options %||% list())))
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
    return(list(kind = "space_parcels", labels = x$labels, lookup = x$lookup %||% NULL))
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
    return(space_parcels(as.character(unlist(x$labels, use.names = FALSE)), lookup = x$lookup %||% NULL))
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
    prepared <- .prepare_col_data_column(x[[nm]])
    list(name = nm, type = prepared$type, data = unname(prepared$data))
  })
  list(
    nrow = nrow(x),
    row_names = rownames(x),
    columns = cols
  )
}

.deserialize_data_frame <- function(x) {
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
      character = as.character(unlist(data, use.names = FALSE)),
      as.character(unlist(data, use.names = FALSE))
    )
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
  lapply(maps, .serialize_map_family_lines)
}

.deserialize_map_families <- function(maps) {
  if (is.null(maps) || !length(maps)) return(list())
  out <- lapply(maps, function(lines) .deserialize_map_family_lines(as.character(unlist(lines, use.names = FALSE))))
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
    metadata = .serialize_metadata(probe$metadata %||% list()),
    columns = probe$columns %||% list(),
    col_data = .serialize_data_frame(probe$col_data %||% NULL),
    row_data = .serialize_data_frame(probe$row_data %||% NULL),
    contrast_data = .serialize_data_frame(probe$contrast_data %||% NULL)
  )
}

.deserialize_probe <- function(probe) {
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
    maps = .deserialize_map_families(probe$maps %||% list()),
    metadata = probe$metadata %||% list(),
    columns = probe$columns %||% list(),
    col_data = .deserialize_data_frame(probe$col_data %||% NULL),
    row_data = .deserialize_data_frame(probe$row_data %||% NULL),
    contrast_data = .deserialize_data_frame(probe$contrast_data %||% NULL)
  )
}

.serialize_plan_meta <- function(meta) {
  if (is.null(meta)) return(list())
  out <- meta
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

.deserialize_plan_meta <- function(meta) {
  if (is.null(meta)) return(list())
  out <- meta
  if (length(out$map_families)) out$map_families <- .deserialize_map_families(out$map_families)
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
  if ("col_data" %in% names(out)) out$col_data <- .deserialize_data_frame(out$col_data)
  if ("row_data" %in% names(out)) out$row_data <- .deserialize_data_frame(out$row_data)
  if ("contrast_data" %in% names(out)) out$contrast_data <- .deserialize_data_frame(out$contrast_data)
  out
}
