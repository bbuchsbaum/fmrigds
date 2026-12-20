# Variance propagation -----------------------------------------------------

# Return nonzero column indices and coefficients without scanning a full sparse
# row. Expanding symmetric and unit-triangular storage preserves implied entries.
.map_rows <- function(M) {
  if (inherits(M, "sparseMatrix")) {
    M <- methods::as(M, "dMatrix")
    M <- methods::as(M, "generalMatrix")
    rows <- methods::as(Matrix::drop0(M), "RsparseMatrix")
    return(function(i) {
      start <- rows@p[i] + 1L
      end <- rows@p[i + 1L]
      pos <- if (end < start) integer() else seq.int(start, end)
      list(idx = rows@j[pos] + 1L, w = rows@x[pos])
    })
  }
  function(i) {
    row <- as.numeric(M[i, ])
    idx <- which(row != 0)
    list(idx = idx, w = row[idx])
  }
}

#' Propagate variance assuming independent samples
#'
#' @param M Mapping matrix \code{[n_target x n_source]}
#' @param beta Effect array \code{[n_source x n_subject x n_contrast]}
#' @param var Variance array (same dims as beta)
#'
#' @return List with `beta` and `var` arrays in target space
#' @keywords internal
propagate_variance_independent <- function(M, beta, var) {
  stopifnot(is.array(beta), is.array(var), identical(dim(beta), dim(var)))
  if (!is.matrix(M) && !inherits(M, "Matrix")) {
    stop("M must be matrix or Matrix", call. = FALSE)
  }
  # Sparse products skip structural zeros, including when an unused input
  # is missing. Remove explicitly stored zeros to give them the same meaning.
  if (inherits(M, "sparseMatrix") || any(!is.finite(beta)) || any(!is.finite(var))) {
    M <- Matrix::drop0(Matrix::Matrix(M, sparse = TRUE))
  }
  dims <- dim(beta)
  out_dim <- c(nrow(M), dims[-1L])
  empty_rows <- Matrix::rowSums(M != 0) == 0
  apply_weights <- function(weights, values) {
    product <- weights %*% matrix(values, nrow = dims[1L])
    out <- array(as.numeric(product), dim = out_dim)
    if (any(empty_rows)) {
      out[empty_rows, , ] <- NA_real_
    }
    out
  }
  list(beta = apply_weights(M, beta), var = apply_weights(M^2, var))
}

#' Propagate variance using supplied covariance blocks
#'
#' `cov_provider(idx)` describes the *spatial correlation structure* among the
#' source samples `idx` that feed one target sample. It may return either a
#' correlation matrix or a covariance matrix; in both cases only its correlation
#' structure is used (a covariance is converted as with [stats::cov2cor()]). The
#' variances come from `var`, so each subject/contrast keeps its own
#' uncertainty: for target row `w = M[i, idx]` and
#' `D = diag(sqrt(var[idx, j, k]))`,
#' `Var_target[i, j, k] = w' D R D w`, where `R` is the correlation implied by
#' `cov_provider(idx)`. When `cov_provider` returns a covariance whose diagonal
#' equals `var[idx, j, k]`, this reproduces `w' Sigma w` exactly. Source indices
#' whose provider diagonal is zero or non-finite are treated as uncorrelated
#' with the others.
#'
#' @param M Mapping matrix \code{[n_target x n_source]}
#' @param beta Effect array in source space
#' @param var Variance array (diagonal entries) in source space
#' @param cov_provider Function of source indices returning a square
#'   correlation (or covariance) matrix for those indices
#'
#' @return List with mapped `beta` and `var`
#' @keywords internal
propagate_variance_covariance <- function(M, beta, var, cov_provider) {
  if (!is.function(cov_provider)) {
    stop("cov_provider must be a function", call. = FALSE)
  }
  stopifnot(is.array(beta), is.array(var), identical(dim(beta), dim(var)))
  if (!is.matrix(M) && !inherits(M, "Matrix")) {
    stop("M must be matrix or Matrix", call. = FALSE)
  }
  row_at <- .map_rows(M)

  dims <- dim(beta)
  n_target <- nrow(M)
  n_source <- dims[1]
  n_jk <- dims[2] * dims[3]

  # Flatten subject x contrast so each target needs one matrix product.
  beta_flat <- matrix(beta, nrow = n_source, ncol = n_jk)
  var_flat <- matrix(var, nrow = n_source, ncol = n_jk)
  sd_flat <- sqrt(pmax(var_flat, 0))
  sd_flat[!is.finite(var_flat)] <- NA_real_

  beta_out <- matrix(NA_real_, nrow = n_target, ncol = n_jk)
  var_out <- matrix(NA_real_, nrow = n_target, ncol = n_jk)

  for (i in seq_len(n_target)) {
    row <- row_at(i)
    idx <- row$idx
    if (!length(idx)) next
    w <- row$w
    Sigma <- cov_provider(idx)
    if (!is.matrix(Sigma) || nrow(Sigma) != length(idx) || ncol(Sigma) != length(idx)) {
      stop("cov_provider must return square matrix matching index length", call. = FALSE)
    }
    R <- .cov_to_correlation(Sigma)

    beta_out[i, ] <- drop(crossprod(w, beta_flat[idx, , drop = FALSE]))
    # S[, jk] = w * sd[idx, jk];  Var = diag(S' R S) = colSums(S * (R %*% S))
    S <- w * sd_flat[idx, , drop = FALSE]
    var_out[i, ] <- colSums(S * (R %*% S))
  }

  list(
    beta = array(beta_out, dim = c(n_target, dims[2], dims[3])),
    var = array(var_out, dim = c(n_target, dims[2], dims[3]))
  )
}

.cov_to_correlation <- function(Sigma) {
  Sigma <- (Sigma + t(Sigma)) / 2
  d <- diag(Sigma)
  ok <- is.finite(d) & d > 0
  s <- numeric(length(d))
  s[ok] <- 1 / sqrt(d[ok])
  R <- Sigma * tcrossprod(s)
  R[!ok, ] <- 0
  R[, !ok] <- 0
  diag(R) <- 1
  R
}
