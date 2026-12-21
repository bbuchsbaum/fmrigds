# Alignment execution -----------------------------------------------------

apply_align <- function(family, arrays, subjects, space) {
  operators <- family$by_subject
  uncertainty <- family$uncertainty %||% UncertaintyRule("independent")

  if (!all(c("beta", "var") %in% names(arrays))) {
    stop("align() requires beta and var assays", call. = FALSE)
  }
  if (inherits(family$from, "gds_space") && !is.null(space) &&
      !.same_map_space(family$from, space)) {
    stop(
      "align(): declared family source space does not match the current sample axis (including its order). ",
      "Rebuild the alignment family for the current space.",
      call. = FALSE
    )
  }

  subject_names <- subjects
  if (is.null(names(operators))) names(operators) <- subject_names

  target_space <- family$to
  first_mat <- .align_matrix(operators[[subject_names[1]]])
  n_target <- nrow(first_mat)
  expected_target <- if (inherits(target_space, "space_sample_labels") ||
                         inherits(target_space, "space_parcels")) {
    length(target_space$labels)
  } else if (inherits(target_space, "space_voxel")) {
    if (!is.null(target_space$mask_idx) && identical(target_space$storage, "packed")) {
      length(target_space$mask_idx)
    } else {
      prod(target_space$dim)
    }
  } else {
    NULL
  }
  if (!is.null(expected_target) && n_target != expected_target) {
    stop(sprintf(
      "align(): operator row count (%d) does not match target space sample count (%d).",
      n_target, expected_target
    ), call. = FALSE)
  }
  dims <- dim(arrays[["beta"]])
  n_subjects <- dims[2]
  n_contrasts <- dims[3]

  had_stats <- any(c("z", "p") %in% names(arrays))
  rowwise_df <- uncertainty$df_rule %in% c("shared", "satterthwaite")

  new_beta <- array(NA_real_, dim = c(n_target, n_subjects, n_contrasts))
  new_var <- array(NA_real_, dim = c(n_target, n_subjects, n_contrasts))
  df_arr <- arrays[["df"]]
  new_df <- if (!is.null(df_arr) && rowwise_df) {
    array(NA_real_, dim = c(n_target, n_subjects, n_contrasts))
  } else {
    NULL
  }

  for (j in seq_len(n_subjects)) {
    subj_id <- subject_names[j]
    mat <- .align_matrix(operators[[subj_id]])
    if (nrow(mat) != n_target) {
      stop("align(): all subject operators must map to the same number of target samples", call. = FALSE)
    }
    .check_map_columns(mat, arrays, context = sprintf("align() [subject '%s']", subj_id))
    beta_j <- arrays[["beta"]][, j, , drop = FALSE]
    var_j <- arrays[["var"]][, j, , drop = FALSE]

    res <- .map_effect_variance(mat, beta_j, var_j, uncertainty)

    new_beta[, j, ] <- res$beta[, 1, ]
    new_var[, j, ] <- res$var[, 1, ]

    if (!is.null(new_df)) {
      df_res <- .map_df(mat, var_j, df_arr[, j, , drop = FALSE], uncertainty)
      new_df[, j, ] <- df_res[, 1, ]
    }
  }

  # Legacy independent df_rule = "none" carries globally constant model df.
  if (is.null(new_df) && uncertainty$mode == "independent" && !is.null(df_arr)) {
    new_df <- .broadcast_constant_df(df_arr, n_target)
  }

  out <- list(beta = new_beta, var = new_var, df = new_df)
  arrays <- .reset_after_transform(out, c("beta", "var", "df"),
                                  had_stats = had_stats && uncertainty$mode == "independent")

  list(arrays = arrays, space = target_space)
}

.align_matrix <- function(entry) {
  if (is.list(entry) && !is.null(entry$matrix)) {
    mat <- entry$matrix
    return(if (inherits(mat, "Matrix")) mat else as.matrix(mat))
  }
  if (is.matrix(entry) || inherits(entry, "Matrix")) return(entry)
  stop("Subject map must be matrix or list(matrix = ..)", call. = FALSE)
}
