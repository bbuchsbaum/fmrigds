# Map execution -----------------------------------------------------------

apply_map_to <- function(node, arrays, source_space = NULL) {
  combine <- node$combine
  if (!is.null(combine)) {
    combine <- match.arg(combine, c("stouffer", "fisher"))
  }

  map_obj <- node$map
  if (inherits(map_obj, "map_linear")) {
    map <- map_obj$operator
    if (!is.null(map_obj$by_subject)) {
      stop("Subject-specific maps require align(); call align() before map_to().", call. = FALSE)
    }
    .check_declared_map_spaces(map_obj, source_space, node$target_space)
  } else {
    map <- map_obj
  }

  if (!is.matrix(map) && !inherits(map, "Matrix")) {
    stop("map must be matrix or map_linear", call. = FALSE)
  }
  .check_map_columns(map, arrays, context = "map_to()")

  has_beta_var <- all(c("beta", "var") %in% names(arrays))

  if (has_beta_var) {
    arrays <- .map_with_effect_scale(arrays, map, node$uncertainty)
  } else {
    if (!node$uncertainty$mode %in% c("independent", "none")) {
      stop("Unsupported uncertainty mode for evidence combination: ", node$uncertainty$mode, call. = FALSE)
    }
    arrays <- .map_without_effect_scale(arrays, map, combine)
  }

  list(arrays = arrays, space = node$target_space)
}

.check_declared_map_spaces <- function(map, source_space, target_space) {
  if (!is.null(source_space) && !.same_map_space(map$from, source_space)) {
    stop("map_to(): declared map source space does not match the current sample axis (including its order). Rebuild the map for the current space.", call. = FALSE)
  }
  if (!.same_map_space(map$to, target_space)) {
    stop("map_to(): declared map target space does not match target_space (including its order).", call. = FALSE)
  }
  invisible(TRUE)
}

.same_map_space <- function(x, y) {
  if (is.character(x) || is.character(y)) return(identical(x, y))
  if (!(inherits(x, "gds_space") && inherits(y, "gds_space"))) return(FALSE)
  if (!identical(x$type, y$type)) return(FALSE)
  if (inherits(x, "space_sample_labels") || inherits(x, "space_parcels")) {
    return(identical(as.character(x$labels), as.character(y$labels)))
  }
  if (inherits(x, "space_voxel")) {
    return(identical(as.integer(x$dim), as.integer(y$dim)) &&
      isTRUE(all.equal(x$affine, y$affine, tolerance = 1e-8, check.attributes = FALSE)) &&
      identical(as.integer(x$mask_idx %||% seq_len(prod(x$dim))),
                as.integer(y$mask_idx %||% seq_len(prod(y$dim)))))
  }
  identical(x, y)
}

.check_map_columns <- function(map, arrays, context = "map_to()") {
  n_samples <- if (length(arrays)) dim(arrays[[1L]])[1L] else NA_integer_
  if (!is.na(n_samples) && ncol(map) != n_samples) {
    stop(sprintf(
      paste0(
        "%s: the map has %d columns but the data currently has %d samples. ",
        "The map must be defined on the current sample axis; earlier mask() or ",
        "subset() steps change the number of samples, so build the map for the ",
        "masked/subsetted space (or apply map_to() before masking)."
      ),
      context, ncol(map), n_samples
    ), call. = FALSE)
  }
  invisible(TRUE)
}

.map_with_effect_scale <- function(arrays, map, uncertainty) {
  var_source <- arrays[["var"]]
  df_source <- arrays[["df"]]
  had_stats <- any(c("z", "p") %in% names(arrays))

  res <- .map_effect_variance(map, arrays[["beta"]], arrays[["var"]], uncertainty)

  out <- list(beta = res$beta, var = res$var)
  if (!is.null(df_source)) {
    out$df <- .map_df(map, var_source, df_source, uncertainty)
  }

  .reset_after_transform(out, c("beta", "var", "df"),
                         had_stats = had_stats && uncertainty$mode == "independent")
}

.map_effect_variance <- function(map, beta, var, uncertainty) {
  switch(uncertainty$mode,
    independent = propagate_variance_independent(map, beta, var),
    cov_provider = propagate_variance_covariance(map, beta, var, uncertainty$cov_provider),
    stop("Unsupported uncertainty mode: ", uncertainty$mode, call. = FALSE)
  )
}

.map_df <- function(map, var_source, df_source, uncertainty) {
  if (uncertainty$mode == "cov_provider") {
    if (identical(uncertainty$df_rule, "satterthwaite")) {
      stop("Satterthwaite df requires independent uncertainty", call. = FALSE)
    }
    if (identical(uncertainty$df_rule, "shared")) {
      return(.shared_model_df(map, df_source))
    }
    return(NULL)
  }
  if (identical(uncertainty$df_rule, "satterthwaite")) {
    return(aggregate_df_satterthwaite(map, var_source, df_source))
  }
  .broadcast_constant_df(df_source, nrow(map))
}

.map_without_effect_scale <- function(arrays, map, combine) {
  if (is.null(combine)) {
    stop("map_to requires beta/var or an explicit combiner when only test statistics are available.", call. = FALSE)
  }

  if (combine == "stouffer") {
    if (!"z" %in% names(arrays)) stop("Stouffer combine requires z-scores", call. = FALSE)
    arrays <- .combine_stouffer(arrays, map)
    keep <- c("z", "p")
  } else if (combine == "fisher") {
    if (!"z" %in% names(arrays) && !"p" %in% names(arrays)) {
      stop("Fisher combine requires z-scores or p-values", call. = FALSE)
    }
    arrays <- .combine_fisher(arrays, map)
    keep <- c("chi2", "df", "p", "z")
  }

  # Only the combiner outputs live on the target sample axis; drop the rest.
  arrays[intersect(keep, names(arrays))]
}

.combine_stouffer <- function(arrays, map) {
  row_at <- .map_rows(map)
  z_arr <- arrays[["z"]]
  dims <- dim(z_arr)
  n_target <- nrow(map)
  z_out <- array(NA_real_, dim = c(n_target, dims[2], dims[3]))

  for (i in seq_len(n_target)) {
    row <- row_at(i)
    w <- row$w
    idx <- row$idx
    denom <- sum(w^2)
    if (denom <= 0) next
    for (j in seq_len(dims[2])) {
      for (k in seq_len(dims[3])) {
        z_out[i, j, k] <- sum(w * z_arr[idx, j, k]) / sqrt(denom)
      }
    }
  }

  arrays$z <- z_out
  arrays$p <- 2 * stats::pnorm(-abs(z_out))
  arrays
}

.combine_fisher <- function(arrays, map) {
  has_z <- "z" %in% names(arrays)
  if (!has_z) .validate_combiner_p(arrays[["p"]])
  row_at <- .map_rows(map)
  z_arr <- arrays[["z"]]
  p_arr <- arrays[["p"]]
  dims <- if (has_z) dim(z_arr) else dim(p_arr)
  n_target <- nrow(map)
  chi_out <- array(NA_real_, dim = c(n_target, dims[2], dims[3]))
  df_out <- array(NA_real_, dim = c(n_target, dims[2], dims[3]))
  log_p_out <- array(NA_real_, dim = c(n_target, dims[2], dims[3]))

  for (i in seq_len(n_target)) {
    idx <- row_at(i)$idx
    if (!length(idx)) next
    for (j in seq_len(dims[2])) {
      for (k in seq_len(dims[3])) {
        if (has_z) {
          # Work on the log scale so far-tail z values do not underflow to
          # p = 0 (which would make chi2 infinite).
          log_p <- log(2) + stats::pnorm(-abs(z_arr[idx, j, k]), log.p = TRUE)
        } else {
          log_p <- log(p_arr[idx, j, k])
        }
        chi <- -2 * sum(log_p)
        df_val <- 2 * length(log_p)
        chi_out[i, j, k] <- chi
        df_out[i, j, k] <- df_val
        log_p_out[i, j, k] <- stats::pchisq(chi, df_val, lower.tail = FALSE, log.p = TRUE)
      }
    }
  }

  arrays$chi2 <- chi_out
  arrays$df <- df_out
  arrays$p <- exp(log_p_out)
  arrays$z <- stats::qnorm(log_p_out - log(2), lower.tail = FALSE, log.p = TRUE)
  arrays
}
