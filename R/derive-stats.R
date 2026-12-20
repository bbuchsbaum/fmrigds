# Statistical derivations --------------------------------------------------

#' Execute derivation operations on assay arrays
#'
#' @param arrays Named list of arrays (sample x subject x contrast)
#' @param what Character vector of assay names to derive
#' @param options List of options (e.g., overwrite = TRUE)
#'
#' @return Named list of arrays including derived assays
#' @keywords internal
execute_derive <- function(arrays, what, options = list()) {
  overwrite <- isTRUE(options$overwrite)
  for (target in unique(as.character(what))) {
    if (target %in% names(arrays) && !overwrite) next

    arrays[[target]] <- switch(target,
      var = derive_var(arrays),
      se  = derive_se(arrays),
      t   = derive_t(arrays),
      z   = derive_z(arrays),
      p   = derive_p(arrays),
      stop("Unknown derivation target: ", target, call. = FALSE)
    )
  }
  arrays
}

derive_var <- function(arrays) {
  if (!"se" %in% names(arrays)) {
    stop("Cannot derive var: standard error 'se' not available", call. = FALSE)
  }
  arrays$se^2
}

derive_se <- function(arrays) {
  if (!"var" %in% names(arrays)) {
    stop("Cannot derive se: variance 'var' not available", call. = FALSE)
  }
  sqrt(arrays$var)
}

derive_t <- function(arrays) {
  if (!all(c("beta", "var") %in% names(arrays))) {
    stop("Cannot derive t: require 'beta' and 'var'", call. = FALSE)
  }
  arrays$beta / sqrt(arrays$var)
}

derive_z <- function(arrays) {
  if (all(c("t", "df") %in% names(arrays))) {
    t <- arrays$t
    df <- .broadcast_df(arrays$df, dim(t))
    # Work on the log scale: the two-sided-equivalent z has the same one-tail
    # probability as |t|. `qnorm(1 - p/2)` loses all precision (Inf) once p
    # underflows relative to 1, e.g. t = 12 with df = 100.
    log_tail <- stats::pt(-abs(t), df, log.p = TRUE)
    return(-stats::qnorm(log_tail, log.p = TRUE) * sign(t))
  }

  if ("p" %in% names(arrays)) {
    if (!"beta" %in% names(arrays)) {
      stop("Cannot derive signed z from p without effect sign (beta)", call. = FALSE)
    }
    return(.z_from_two_sided_p(arrays$p) * sign(arrays$beta))
  }

  # Derive signed z from F on the log scale so large F values do not underflow
  # pf() to 0 (and z to Inf).
  if (all(c("F", "df1", "df2") %in% names(arrays))) {
    if (!"beta" %in% names(arrays)) {
      stop("Cannot derive signed z from F without effect sign (beta); use p or Fisher/Lancaster combiners.", call. = FALSE)
    }
    log_pF <- stats::pf(arrays$F, arrays$df1, arrays$df2, lower.tail = FALSE, log.p = TRUE)
    return(-stats::qnorm(log_pF - log(2), log.p = TRUE) * sign(arrays$beta))
  }

  stop("Cannot derive z: require {t, df} or {p, beta}", call. = FALSE)
}

# |z| with two-sided tail probability p, computed with the upper tail so that
# tiny p-values map to large finite z instead of Inf.
.z_from_two_sided_p <- function(p) {
  stats::qnorm(p / 2, lower.tail = FALSE)
}

derive_p <- function(arrays) {
  if (all(c("t", "df") %in% names(arrays))) {
    t <- arrays[["t"]]
    df <- .broadcast_df(arrays[["df"]], dim(t))
    return(2 * stats::pt(-abs(t), df))
  }
  if ("z" %in% names(arrays)) {
    return(2 * stats::pnorm(-abs(arrays[["z"]])))
  }
  if (all(c("F", "df1", "df2") %in% names(arrays))) {
    return(stats::pf(arrays[["F"]], arrays[["df1"]], arrays[["df2"]], lower.tail = FALSE))
  }
  if (all(c("chi2", "df") %in% names(arrays))) {
    chi2 <- arrays[["chi2"]]
    df <- .broadcast_df(arrays[["df"]], dim(chi2))
    return(stats::pchisq(chi2, df, lower.tail = FALSE))
  }
  stop("Cannot derive p: missing required assays", call. = FALSE)
}

# Degrees of freedom aggregation -------------------------------------------

aggregate_df_satterthwaite <- function(M, var_source, df_source) {
  if (is.null(df_source)) {
    stop("Satterthwaite aggregation requires source df", call. = FALSE)
  }

  dims <- dim(var_source)
  n_target <- nrow(M)
  n_jk <- dims[2L] * dims[3L]
  var_flat <- matrix(var_source, nrow = dims[1L], ncol = n_jk)
  df_flat <- matrix(df_source, nrow = dims[1L], ncol = n_jk)
  df_out <- matrix(NA_real_, nrow = n_target, ncol = n_jk)

  row_at <- .map_rows(M)
  for (i in seq_len(n_target)) {
    row <- row_at(i)
    idx <- row$idx
    if (!length(idx)) next
    w <- row$w
    w2 <- w^2
    w4 <- w2^2
    s2 <- var_flat[idx, , drop = FALSE]
    df_sub <- df_flat[idx, , drop = FALSE]
    numerator <- (drop(crossprod(w2, s2)))^2
    denominator <- drop(crossprod(w4, (s2^2) / df_sub))
    ok <- is.finite(numerator) & is.finite(denominator) & denominator > 0
    if (any(ok)) {
      df_out[i, ok] <- numerator[ok] / denominator[ok]
    }
  }
  array(df_out, dim = c(n_target, dims[2L], dims[3L]))
}

.shared_model_df <- function(map, df_source) {
  row_at <- .map_rows(map)
  out <- array(NA_real_, c(nrow(map), dim(df_source)[-1L]))
  for (i in seq_len(nrow(map))) {
    idx <- row_at(i)$idx
    if (!length(idx)) next
    for (j in seq_len(dim(out)[2L])) {
      for (k in seq_len(dim(out)[3L])) {
        df <- df_source[idx, j, k]
        if (anyNA(df)) next
        if (any(df != df[1L])) stop("Shared model df differ among contributors", call. = FALSE)
        out[i, j, k] <- df[1L]
      }
    }
  }
  out
}

.broadcast_df <- function(df, target_dim) {
  if (length(dim(df)) == 3L) {
    d <- dim(df)
    if (identical(d, target_dim)) return(df)
    if (d[1L] == 1L && d[2L] == target_dim[2L] && d[3L] == target_dim[3L]) {
      return(df[rep(1L, target_dim[1L]), , , drop = FALSE])
    }
    if (d[1L] == target_dim[1L] && d[2L] == 1L && d[3L] == target_dim[3L]) {
      return(df[, rep(1L, target_dim[2L]), , drop = FALSE])
    }
    if (d[1L] == target_dim[1L] && d[2L] == target_dim[2L] && d[3L] == 1L) {
      return(df[, , rep(1L, target_dim[3L]), drop = FALSE])
    }
    stop("Incompatible 3D df dimensions for target array", call. = FALSE)
  }
  if (length(dim(df)) == 2L) {
    d <- dim(df)
    if (identical(d, target_dim[2:3])) {
      return(aperm(array(df, dim = c(target_dim[2L], target_dim[3L], target_dim[1L])), c(3L, 1L, 2L)))
    }
    if (identical(d, target_dim[1:2])) {
      return(array(df, dim = target_dim))
    }
    stop("Incompatible 2D df dimensions for target array", call. = FALSE)
  }
  if (is.null(dim(df))) {
    n <- length(df)
    if (n == 1L) {
      return(array(df, dim = target_dim))
    }
    if (n == target_dim[2L] && n != target_dim[1L]) {
      return(array(rep(df, each = target_dim[1L]), dim = target_dim))
    }
    if (n == target_dim[1L] || n == prod(target_dim)) {
      return(array(df, dim = target_dim))
    }
    stop("Incompatible vector df length for target array", call. = FALSE)
  }
  stop("Unsupported df dimensions", call. = FALSE)
}
