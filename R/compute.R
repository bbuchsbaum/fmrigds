#' Materialise a plan into a realised GDS
#'
#' @param x Plan or source
#' @param sink Storage sink ("memory" for in-memory data, "h5" to write a GDS HDF5 store)
#' @param path Output path when `sink = "h5"`
#' @param sink_options Optional list of sink-specific options
#' @param block Optional list of sample, subject and contrast indices on the
#'   source axes. Subject-level reducer inputs such as `options$X` and
#'   `options$group` should follow the planned subject order before blocking.
#' @param assays Optional character vector to return raw arrays instead of GDS object
#' @param ... Reserved for future use
#'
#' @return A realised [`gds`] object
#' @name compute
#' @examples
#' d <- expand.grid(sample = c("left", "right"), subject = c("s1", "s2", "s3"),
#'                  contrast = "task", stringsAsFactors = FALSE)
#' d$beta <- 1:6
#' d$var <- 1
#' plan <- gds(d, format = "tabular")
#' assay(compute(plan, block = list(subject = 3:1)), "beta")
#' @export
compute <- function(x,
                    sink = c("memory", "h5"),
                    path = NULL,
                    sink_options = list(),
                    block = NULL,
                    assays = NULL,
                    ...) {
  if (inherits(x, "fmri_group_plan")) {
    if (!identical(match.arg(sink), "memory") || !is.null(path) ||
        length(sink_options) || !is.null(block) || !is.null(assays)) {
      stop(
        "Frame group plans currently support only compute(plan) to an in-memory result frame.",
        call. = FALSE
      )
    }
    return(.compute_group_plan(x))
  }
  sink <- match.arg(sink)
  plan <- as_plan(x)
  plan <- optimize_plan(plan)

  adapter <- get_adapter(plan$source$adapter)
  handle <- adapter$open(plan$source$source)
  on.exit({
    if (!is.null(adapter$close)) adapter$close(handle)
  }, add = TRUE)

  all_assays <- plan$source$probe$assays
  columns <- .source_columns(plan)

  probe <- plan$source$probe
  .check_source_axes(plan, handle)

  # Push a safe leading sample-only subset_axis node into read_block when the
  # caller did not specify `block` and the adapter natively supports sample
  # blocks (e.g. HDF5, memory, tabular), avoiding full-dataset reads for small
  # subsets while keeping provenance and digest unchanged.
  pushed_leading_sample <- FALSE
  exec_nodes_plan <- plan
  if (is.null(block) && is.null(assays) &&
      isTRUE(adapter$capabilities$sample_blocks) &&
      length(plan$nodes) >= 1L &&
      identical(plan$nodes[[1L]]$op, "subset_axis") &&
      !is.null(plan$nodes[[1L]]$sample) &&
      is.null(plan$nodes[[1L]]$subject) &&
      is.null(plan$nodes[[1L]]$contrast)) {
    cand <- tryCatch(
      .coerce_index(plan$nodes[[1L]]$sample, probe$space, probe$dims[["sample"]]),
      error = function(e) NULL
    )
    if (!is.null(cand) && length(cand) > 0L && !anyDuplicated(cand)) {
      block <- list(sample = cand)
      exec_nodes_plan$nodes <- plan$nodes[-1L]
      pushed_leading_sample <- TRUE
    }
  }

  # Adapters without axis block pushdown must be sliced here. Never
  # guess whether a full-length permutation was honoured from its length.
  read_block <- block
  fallback <- list()
  for (axis in c("sample", "subject", "contrast")) {
    if (is.null(block[[axis]])) next
    idx <- .normalize_block_index(block[[axis]], probe$dims[[axis]], axis)
    if (!length(idx) || anyDuplicated(idx)) stop("Empty or duplicated ", axis, " block index.")
    block[[axis]] <- read_block[[axis]] <- idx
    if (!isTRUE(adapter$capabilities[[paste0(axis, "_blocks")]])) {
      fallback[[axis]] <- idx
      # For sample subsets on legacy adapters without explicit capabilities,
      # still forward proper subsets to read() (preserving adapter hook tests),
      # but strip full-length permutations so they cannot be double-permuted.
      if (axis != "sample" || length(idx) == probe$dims[["sample"]]) {
        read_block[[axis]] <- NULL
      }
    }
  }

  # If assays explicitly requested, return raw arrays (adapter-level read)
  read_assays <- assays %||% .initial_assays_for_plan(plan, all_assays)
  arrays <- adapter$read(
    handle,
    assays = read_assays,
    block = read_block,
    effect_cols = columns$effect_cols,
    subject_col = columns$subject_col,
    sample_col = columns$sample_col,
    contrast_col = columns$contrast_col,
    mask_idx = plan$source$probe$mask_idx,
    spatial_dim = plan$source$probe$spatial_dim,
    n_contrasts = plan$source$probe$n_contrasts,
    temporal_policy = plan$meta$temporal_policy %||% NULL,
    contrast_matrix = plan$meta$contrast_matrix %||% NULL,
    contrast_names = plan$meta$contrast_names %||% NULL
  )

  if (length(fallback) && length(arrays)) {
    n_read <- dim(arrays[[1L]])[1L]
    i <- if (!is.null(fallback$sample) && n_read == probe$dims[["sample"]]) {
      fallback$sample
    } else {
      seq_len(n_read)
    }
    j <- fallback$subject %||% seq_len(dim(arrays[[1L]])[2L])
    k <- fallback$contrast %||% seq_len(dim(arrays[[1L]])[3L])
    arrays <- lapply(arrays, function(a) a[i, j, k, drop = FALSE])
  }
  if (!is.null(assays)) return(arrays)
  # A beta-only fmristore (e.g. a parcel time series) has no sampling
  # uncertainty. Match the latent adapter's missing SE representation.
  if (plan$source$adapter == "fmristore" && "beta" %in% names(arrays) &&
      !any(c("se", "var") %in% all_assays) && is.null(arrays[["se"]])) {
    arrays$se <- array(NA_real_, dim(arrays$beta))
  }
  subjects_in <- probe$subjects
  contrasts_in <- probe$contrasts
  cd <- contrast_data(plan)
  if (!is.null(block$subject)) subjects_in <- subjects_in[block$subject]
  if (!is.null(block$contrast)) {
    contrasts_in <- contrasts_in[block$contrast]
    if (!is.null(cd)) cd <- cd[block$contrast, , drop = FALSE]
  }
  if (length(arrays) && any(dim(arrays[[1L]])[2:3] != c(length(subjects_in), length(contrasts_in)))) {
    stop("Adapter returned subject or contrast dimensions inconsistent with the planned axes.")
  }

  # A sample block restricts the realised sample axis: subset the space and
  # row_data to the samples actually read so they stay aligned with the arrays.
  init <- .block_initial_axes(plan, arrays, block)

  execution_plan <- exec_nodes_plan
  if (!is.null(block$subject)) {
    execution_plan <- .bind_block_options(exec_nodes_plan, subjects_in)
  }
  node_result <- .apply_plan_nodes(
    arrays,
    execution_plan,
    init$space,
    subjects_in,
    contrasts = contrasts_in,
    col_data = col_data(plan),
    row_data = init$row_data,
    contrast_data = cd
  )
  arrays <- node_result$arrays

  subjects <- node_result$subjects %||% subjects_in
  contrasts <- node_result$contrasts %||% contrasts_in
  space <- node_result$space
  subset_info <- node_result$subset
  row_data_final <- if ("row_data" %in% names(node_result)) {
    node_result$row_data
  } else {
    row_data(plan)
  }
  if (!("row_data" %in% names(node_result)) && !is.null(row_data_final) && !is.null(subset_info$samples)) {
    row_data_final <- row_data_final[subset_info$samples, , drop = FALSE]
  }
  # Harmonize col_data with current subjects; drop if mismatched (e.g., after reduce to group-level)
  col_data_final <- col_data(plan)
  if (!is.null(col_data_final)) {
    rn <- rownames(col_data_final)
    if (length(subjects) == 1L && identical(subjects, "meta")) {
      col_data_final <- NULL
    } else if (is.null(rn) || !all(subjects %in% rn)) {
      col_data_final <- NULL
    } else {
      col_data_final <- col_data_final[subjects, , drop = FALSE]
    }
  }

  metadata <- plan$source$probe$metadata
  # Covariance attachments carried over from an earlier reduce are indexed by
  # the original sample and contrast axes; once this plan narrows or transforms
  # those axes they no longer line up with the assays, so drop them (the cov:*
  # assays are subset along with everything else).
  narrows <- !is.null(block$sample) || !is.null(block$contrast) ||
    any(vapply(plan$nodes, function(n) {
      (identical(n$op, "subset_axis") && (!is.null(n$sample) || !is.null(n$contrast))) ||
        n$op %in% c("mask_policy", "map", "align_to_group")
    }, logical(1)))
  if (narrows && length(metadata$attachments)) {
    keep <- !vapply(metadata$attachments,
                    function(a) is.list(a) && identical(a$type, "cov_tri"), logical(1))
    metadata$attachments <- metadata$attachments[keep]
  }
  gds <- new_gds(
    assays = arrays,
    space = space,
    subjects = subjects,
    contrasts = contrasts,
    col_data = col_data_final,
    row_data = row_data_final,
    metadata = metadata
  )

  contrast_data_final <- if ("contrast_data" %in% names(node_result)) {
    node_result$contrast_data
  } else {
    contrast_data(plan)
  }
  if (!is.null(contrast_data_final)) {
    if (!is.null(contrasts) && nrow(contrast_data_final) == length(contrasts)) {
      rownames(contrast_data_final) <- contrasts
    }
    info <- gds$metadata$contrast_info %||% list()
    info$data <- contrast_data_final
    gds$metadata$contrast_info <- info
  }

  if (length(node_result$designs)) {
    existing_designs <- gds$metadata$design_mats %||% list()
    gds$metadata$design_mats <- c(existing_designs, node_result$designs)
  }
  if (length(node_result$attachments)) {
    existing_att <- gds$metadata$attachments %||% list()
    gds$metadata$attachments <- utils::modifyList(existing_att, node_result$attachments)
  }

  registry <- list()
  if (length(plan$source$probe$maps %||% list())) {
    registry[names(plan$source$probe$maps)] <- plan$source$probe$maps
  }
  if (length(plan$meta$map_families %||% list())) {
    registry[names(plan$meta$map_families)] <- plan$meta$map_families
  }
  if (length(registry)) {
    gds$metadata$map_families <- registry
  }

  for (node in plan$nodes) {
    params <- switch(node$op,
      subset_axis = list(sample = node$sample, subject = node$subject, contrast = node$contrast),
      align_to_group = list(
        family = node$family_name %||% node$family$name %||% NA_character_,
        type = node$type %||% node$family$type %||% NA_character_
      ),
      mask_policy = list(scope = node$policy$scope, rule = node$policy$rule, threshold = node$policy$threshold),
      map = list(combine = node$combine, uncertainty = node$uncertainty$mode),
      reduce = list(method = node$method, weights = node$weights, by = node$by),
      posthoc = list(method = node$method),
      write = list(path = node$path, format = node$format),
      list()
    )
    gds$metadata <- add_provenance_node(gds$metadata, node$op, params)
  }
  plan_digest <- digest_plan(plan)
  gds$metadata$provenance$digest <- if (length(block) && !pushed_leading_sample) {
    digest::digest(list(plan = plan_digest, block = block), algo = "xxhash64")
  } else plan_digest

  # Re-run plan nodes that depend on col_data (e.g., build X from formula) if needed
  # Build X during reduce execution using gds$col_data if available.

  if (sink == "h5") {
    if (is.null(path) || !nzchar(path)) {
      stop("`path` must be provided when sink = 'h5'", call. = FALSE)
    }
    .write_export(gds, "h5", path, sink_options)
  }

  if (length(node_result$writes)) {
    for (node in node_result$writes) {
      .write_export(gds, node$format, node$path, node$options)
    }
  }

  gds
}

#' Compute a stable digest for a plan
#'
#' @param plan A gds_plan object
#'
#' @return Character digest hash
#' @noRd
digest_plan <- function(plan) {
  if (inherits(plan, "fmri_group_plan")) {
    .require_frame_deps("digest_plan() on an fmri_group_plan")
    design_digest <- digest::digest(
      list(
        observation_ids = plan$design$observation_ids,
        model_matrix = multidesign::model_matrix(plan$design),
        term_data = multidesign::term_data(plan$design),
        grouping_data = multidesign::grouping_data(plan$design)
      ),
      algo = "xxhash64"
    )
    return(digest::digest(
      list(
        schema_version = plan$schema_version,
        method = plan$method,
        reducer_digest = plan$reducer_digest,
        observation_ids = plan$observation_ids,
        feature_ids = plan$feature_ids,
        space_digest = plan$space_digest,
        estimate = plan$estimate,
        variance = plan$variance,
        estimate_source_fingerprint = plan$estimate_source_fingerprint,
        variance_source_fingerprint = plan$variance_source_fingerprint,
        design = design_digest,
        block_size = plan$block_size,
        memory_budget = plan$memory_budget,
        options = plan$options
      ),
      algo = "xxhash64"
    ))
  }
  digest::digest(list(
    source_hash = plan$source$hash,
    probe = plan$source$probe,
    meta = plan$meta,
    nodes = lapply(plan$nodes, canonicalize_node)
  ), algo = "xxhash64")
}

# Unversioned JSON files were written with either of these two layouts.
.legacy_digest_plan <- function(plan, include_tables = FALSE) {
  canonical <- list(source_hash = plan$source$hash)
  if (include_tables) canonical <- c(canonical, list(
    col_data = plan$meta$col_data,
    contrast_data = plan$meta$contrast_data,
    row_data = plan$meta$row_data,
    adapter_columns = plan$meta$adapter_columns
  ))
  canonical$nodes <- lapply(plan$nodes, canonicalize_node)
  digest::digest(canonical, algo = "xxhash64")
}

#' Canonicalize an operation node
#'
#' @param node Operation node list
#'
#' @return Canonicalized node list
#' @noRd
canonicalize_node <- function(node) {
  params <- node[!names(node) %in% c("op", "node_id")]
  params <- params[order(names(params))]
  list(op = node$op, params = params)
}

# -------------------------------------------------------------------------
# Helpers ------------------------------------------------------------------

.initial_assays_for_plan <- function(plan, all_assays) {
  if (!"beta" %in% all_assays) {
    return(all_assays)
  }
  nodes <- plan$nodes %||% list()
  if (!length(nodes)) {
    return(all_assays)
  }

  for (node in nodes) {
    if (identical(node$op, "subset_axis")) {
      next
    }
    if (identical(node$op, "reduce") &&
        identical(.normalize_reducer_name(node$method), "ols:voxelwise")) {
      return("beta")
    }
    return(all_assays)
  }

  all_assays
}

.apply_plan_nodes <- function(arrays, plan, space, subjects, col_data = NULL, row_data = NULL, contrast_data = NULL,
                              contrasts = plan$source$probe$contrasts) {
  subset_info <- list(samples = NULL, subjects = NULL, contrasts = NULL)
  current_space <- space
  current_subjects <- subjects
  current_contrasts <- contrasts
  current_row_data <- row_data
  current_contrast_data <- contrast_data
  writes <- list()
  designs <- list()
  attachments <- list()
  registry <- list()
  source_maps <- plan$source$probe$maps %||% list()
  if (length(source_maps)) registry[names(source_maps)] <- source_maps
  meta_maps <- plan$meta$map_families %||% list()
  if (length(meta_maps)) registry[names(meta_maps)] <- meta_maps

  drop_cov_attachments <- function(att) {
    if (!length(att)) return(att)
    keep <- !vapply(att, function(a) is.list(a) && identical(a$type, "cov_tri"), logical(1))
    att[keep]
  }

  for (node in plan$nodes) {
    op <- node$op
    if (op == "subset_axis") {
      res <- .apply_subset_node(
        arrays,
        node,
        current_space,
        current_subjects,
        current_contrasts
      )
      arrays <- res$arrays
      subset_info <- res$subset
      # Only touch the sample axis metadata when samples were requested;
      # subject/contrast-only subsets must leave the space untouched.
      if (!is.null(node$sample)) {
        if (!is.null(current_row_data)) {
          current_row_data <- current_row_data[subset_info$samples, , drop = FALSE]
        }
        current_space <- .subset_space(current_space, subset_info$samples)
        attachments <- drop_cov_attachments(attachments)
      }
      if (!is.null(subset_info$subjects)) {
        current_subjects <- current_subjects[subset_info$subjects]
      }
      if (!is.null(subset_info$contrasts)) {
        current_contrasts <- current_contrasts[subset_info$contrasts]
        if (!is.null(current_contrast_data)) {
          current_contrast_data <- current_contrast_data[current_contrasts, , drop = FALSE]
        }
        attachments <- drop_cov_attachments(attachments)
      }
    } else if (op == "derive") {
      arrays <- execute_derive(arrays, node$what, node$options)
    } else if (op == "align_to_group") {
      family <- node$family
      if (is.null(family)) {
        family <- registry[[node$family_name]]
      }
      if (is.null(family)) {
        stop("Align operation requires a registered map family '", node$family_name, "'", call. = FALSE)
      }
      res <- apply_align(family, arrays, current_subjects, current_space)
      arrays <- res$arrays
      current_space <- res$space
      current_row_data <- NULL
      attachments <- drop_cov_attachments(attachments)
      subset_info <- list(samples = NULL, subjects = NULL, contrasts = NULL)
    } else if (op == "mask_policy") {
      res <- apply_mask_policy(node, arrays, current_space)
      arrays <- res$arrays
      current_space <- res$space
      subset_info <- res$subset
      if (!is.null(subset_info$samples) && !is.null(current_row_data)) {
        current_row_data <- current_row_data[subset_info$samples, , drop = FALSE]
      }
      attachments <- drop_cov_attachments(attachments)
    } else if (op == "map") {
      res <- apply_map_to(node, arrays, current_space)
      arrays <- res$arrays
      current_space <- res$space
      current_row_data <- NULL
      attachments <- drop_cov_attachments(attachments)
      subset_info <- list(samples = NULL, subjects = NULL, contrasts = NULL)
    } else if (op == "reduce") {
      res <- apply_reduce(node, arrays, node$weights, current_subjects, col_data, current_contrast_data, current_contrasts,
                          space = current_space)
      arrays <- res$arrays
      current_subjects <- res$subjects %||% "meta"
      current_contrasts <- res$contrasts %||% current_contrasts
      current_contrast_data <- res$contrast_data %||% current_contrast_data
       if (!is.null(res$design_info)) {
        designs <- c(designs, list(res$design_info))
      }
      if (!is.null(res$attachments) && length(res$attachments)) {
        attachments <- c(attachments, res$attachments)
      }
      subset_info <- list(samples = NULL, subjects = NULL, contrasts = NULL)
    } else if (op == "posthoc") {
      res <- apply_posthoc(
        node,
        arrays,
        context = list(
          space = current_space,
          subjects = current_subjects,
          contrasts = current_contrasts,
          row_data = current_row_data
        )
      )
      arrays <- res$arrays
      if (!is.null(res$attachments) && length(res$attachments)) {
        attachments <- c(attachments, res$attachments)
      }
      subset_info <- list(samples = NULL, subjects = NULL, contrasts = NULL)
    } else if (op == "write") {
      writes <- c(writes, list(node))
    } else {
      # TODO: implement derive/map/reduce execution in future sprints
    }
  }
  list(
    arrays = arrays,
    subset = subset_info,
    space = current_space,
    subjects = current_subjects,
    contrasts = current_contrasts,
    row_data = current_row_data,
    contrast_data = current_contrast_data,
    writes = writes,
    designs = designs,
    attachments = attachments
  )
}

.apply_subset_node <- function(arrays,
                               node,
                               current_space,
                               current_subjects,
                               current_contrasts) {
  sample <- node$sample
  subject <- node$subject
  contrast <- node$contrast

  dims <- dim(arrays[[1]])
  samples_idx <- if (is.null(sample)) seq_len(dims[1]) else .coerce_index(sample, current_space, dims[1])
  subjects_idx <- if (is.null(subject)) {
    seq_len(dims[2])
  } else {
    .coerce_named_index(subject, current_subjects, axis = "subject")
  }
  contrasts_idx <- if (is.null(contrast)) {
    seq_len(dims[3])
  } else {
    .coerce_named_index(contrast, current_contrasts, axis = "contrast")
  }

  if (any(is.na(subjects_idx))) stop("Unknown subject in subset operation", call. = FALSE)
  if (any(is.na(contrasts_idx))) stop("Unknown contrast in subset operation", call. = FALSE)

  arrays <- lapply(arrays, function(a) a[samples_idx, subjects_idx, contrasts_idx, drop = FALSE])
  list(arrays = arrays, subset = list(samples = samples_idx, subjects = subjects_idx, contrasts = contrasts_idx))
}

.coerce_index <- function(idx, space, n_samples) {
  if (is.numeric(idx)) return(.validate_positive_index(idx, n_samples, "sample"))
  if (is.logical(idx)) {
    if (length(idx) != n_samples) {
      stop("Logical sample index must match the current sample axis.", call. = FALSE)
    }
    return(which(idx))
  }
  if (is.character(idx) && (inherits(space, "space_parcels") || inherits(space, "space_sample_labels"))) {
    out <- match(idx, as.character(space$labels))
    if (anyNA(out)) stop("Unknown sample in subset operation", call. = FALSE)
    return(out)
  }
  stop("Unsupported index type for samples", call. = FALSE)
}

.coerce_named_index <- function(idx, values, axis) {
  if (is.numeric(idx)) return(.validate_positive_index(idx, length(values), axis))
  if (is.logical(idx)) {
    if (length(idx) != length(values)) {
      stop("Logical ", axis, " index must match the current axis.", call. = FALSE)
    }
    return(which(idx))
  }
  if (is.character(idx)) {
    out <- match(idx, values)
    if (anyNA(out)) stop("Unknown ", axis, " in subset operation", call. = FALSE)
    return(out)
  }
  stop("Unsupported index type for ", axis, call. = FALSE)
}

.validate_positive_index <- function(idx, n, axis) {
  if (anyNA(idx) || any(!is.finite(idx)) || any(idx != as.integer(idx)) ||
      any(idx < 1L) || any(idx > n)) {
    stop("Invalid positional ", axis, " index for current axis.", call. = FALSE)
  }
  as.integer(idx)
}

.subset_space <- function(space, idx) {
  if (is.null(idx)) {
    return(space)
  }
  # pack = TRUE turns a dense voxel space into a packed one over `idx`.
  space_subset(space, idx, pack = TRUE)
}

.block_initial_axes <- function(plan, arrays, block) {
  space <- plan$source$probe$space
  rd <- row_data(plan)
  idx <- block$sample %||% NULL
  if (is.null(idx) || !length(arrays)) {
    return(list(space = space, row_data = rd))
  }
  if (is.logical(idx)) idx <- which(idx)
  n_read <- dim(arrays[[1L]])[1L]
  if (length(idx) != n_read) {
    # Adapter ignored the block; the arrays still span the full sample axis.
    return(list(space = space, row_data = rd))
  }
  if (inherits(space, c("space_voxel", "space_parcels", "space_sample_labels"))) {
    space <- .subset_space(space, idx)
  }
  if (!is.null(rd) && nrow(rd) >= max(idx)) rd <- rd[idx, , drop = FALSE]
  list(space = space, row_data = rd)
}

# Positional model inputs were supplied for the subject order at the reducer
# when the plan was built. A later compute(block=) changes that order before
# earlier subset nodes run. Bind by ID, or fail if the new selection is outside
# the original design. Formula designs already align from keyed col_data.
.bind_block_options <- function(plan, subjects) {
  original <- plan$source$probe$subjects
  for (i in seq_along(plan$nodes)) {
    node <- plan$nodes[[i]]
    if (node$op == "subset_axis" && !is.null(node$subject)) {
      original <- original[.coerce_named_index(node$subject, original, "subject")]
      subjects <- subjects[.coerce_named_index(node$subject, subjects, "subject")]
    }
    if (node$op != "reduce") next
    method <- .normalize_reducer_name(node$method)
    axes <- get_reducer(method)$subject_options
    idx <- match(subjects, original)
    if (identical(idx, seq_along(original))) break
    for (key in names(node$options)) {
      value <- node$options[[key]]
      if (is.null(value) || (key == "X" && !is.null(node$formula))) next
      if (!key %in% names(axes)) {
        # Never guess whether lengths denote subjects, contrasts or features.
        size <- dim(value) %||% length(value)
        if (length(original) > 1L && length(original) %in% size) {
          stop("Ambiguous options$", key, " under subject blocking. Declare subject_options ",
               "in register_reducer() for ", method, ".", call. = FALSE)
        }
        next
      }
      axis <- axes[[key]]
      if (axis == 0L) next
      size <- dim(value) %||% length(value)
      if (axis > length(size) || size[axis] != length(original) || anyNA(idx)) {
        stop("Cannot align options$", key, " to the subject block. Supply it in planned subject order.", call. = FALSE)
      }
      node$options[[key]] <- if (is.null(dim(value))) value[idx] else {
        subs <- lapply(size, seq_len)
        subs[[axis]] <- idx
        do.call(`[`, c(list(value), subs, list(drop = FALSE)))
      }
    }
    plan$nodes[[i]] <- node
    break
  }
  plan
}

.source_columns <- function(plan) {
  cols <- plan$meta$adapter_columns %||% plan$source$probe$columns %||% list()
  if (plan$source$adapter == "tabular") {
    cols$subject_col <- cols$subject_col %||% "subject"
    cols$sample_col <- cols$sample_col %||% "sample"
    cols$contrast_col <- cols$contrast_col %||% "contrast"
  }
  cols
}

# A plan can outlive the file it probed. Do not bind new values to stale IDs.
.check_source_axes <- function(plan, handle) {
  probe <- plan$source$probe
  adapter <- plan$source$adapter
  if (adapter == "tabular") {
    cols <- .source_columns(plan)
    if (!identical(.tabular_synthetic_variance(handle$data), isTRUE(probe$metadata$synthetic_var))) {
      stop("Tabular synthetic variance provenance changed since planning. Rebuild the plan.", call. = FALSE)
    }
    ids <- function(col) as.character(unique(handle$data[[col]]))
    subjects <- ids(cols$subject_col)
    contrasts <- ids(cols$contrast_col)
    if (!is.null(cols$sample_ids) && !identical(ids(cols$sample_col), cols$sample_ids)) {
      stop("Tabular sample axis changed since planning. Rebuild the plan.", call. = FALSE)
    }
  } else if (adapter == "h5") {
    if (isTRUE(.h5_synthetic_variance(handle$file)) && !isTRUE(probe$metadata$synthetic_var)) {
      stop("HDF5 contains synthetic variances missing from the plan. Rebuild the plan.", call. = FALSE)
    }
    subjects <- as.character(.h5_read_dataset(handle$file, "/gds/axes/subjects"))
    contrasts <- as.character(.h5_read_dataset(handle$file, "/gds/axes/contrasts"))
  } else if (adapter == "nftab") {
    cols <- .source_columns(plan)
    design <- neurotabs::nf_design(handle$nftab)
    subjects <- as.character(unique(design[[cols$subject_col]]))
    contrasts <- .nftab_contrast_labels(design, cols$contrast_col, cols$subject_col)
  } else if (adapter == "fmristore") {
    current <- .fmri_probe(handle, temporal_policy = plan$meta$temporal_policy,
                           contrast_matrix = plan$meta$contrast_matrix,
                           contrast_names = plan$meta$contrast_names)
    subjects <- current$subjects
    contrasts <- current$contrasts
    if (isTRUE(current$metadata$synthetic_var) && !isTRUE(probe$metadata$synthetic_var)) {
      stop("Synthetic variance provenance changed. Rebuild the plan.", call. = FALSE)
    }
  } else return(invisible(NULL))
  if (!identical(subjects, probe$subjects) || !identical(contrasts, probe$contrasts)) {
    stop("Subject or contrast axis changed since planning. Rebuild the plan.", call. = FALSE)
  }
  invisible(NULL)
}
