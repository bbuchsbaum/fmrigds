# Core reducer kernels (R prototypes) ----------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

.p_from_z <- function(z, alternative = "two.sided") {
  if (identical(alternative, "greater")) {
    stats::pnorm(z, lower.tail = FALSE)
  } else if (identical(alternative, "less")) {
    stats::pnorm(z, lower.tail = TRUE)
  } else {
    2 * stats::pnorm(-abs(z))
  }
}

.add_meta_reg_z_p <- function(result, alternative = "two.sided") {
  if (is.null(result$coef) || is.null(result$se_coef)) return(result)
  z <- result$coef / result$se_coef
  z[!is.finite(result$se_coef) | result$se_coef <= 0] <- NA_real_
  p <- .p_from_z(as.numeric(z), alternative = alternative)
  dim(p) <- dim(z)
  dimnames(p) <- dimnames(z)
  result$z_coef <- z
  result$p_coef <- p
  result
}

.meta_effective_n <- function(beta, var) {
  colSums(is.finite(beta) & is.finite(var) & var > 0)
}

.colwise_fe <- function(beta, var, eps = 1e-12, alternative = "two.sided", min_subj = 1L) {
  ok <- is.finite(beta) & is.finite(var) & var > 0
  beta_ok <- beta
  beta_ok[!ok] <- NA_real_
  w <- 1 / pmax(var, eps)
  w[!ok] <- NA_real_
  sw <- colSums(w, na.rm = TRUE)
  wy <- colSums(w * beta_ok, na.rm = TRUE)
  mu <- wy / sw
  var_mu <- 1 / sw
  se_mu <- sqrt(var_mu)
  # Q and I2
  resid <- beta_ok - rep(mu, each = nrow(beta))
  Q <- colSums(w * resid * resid, na.rm = TRUE)
  k <- colSums(ok)
  Q[k <= 1L] <- 0
  I2 <- ifelse(k <= 1L | !(Q > eps), 0, pmax(0, (Q - (k - 1)) / Q))
  z_g <- mu / se_mu
  p_g <- .p_from_z(z_g, alternative = alternative)
  out <- list(beta_g = mu, var_g = var_mu, se_g = se_mu, z_g = z_g, p_g = p_g, Q = Q, I2 = I2)
  bad <- k < as.integer(min_subj) | !is.finite(sw) | sw <= 0
  if (any(bad)) {
    out <- lapply(out, function(x) {
      x[bad] <- NA_real_
      x
    })
  }
  out
}

.colwise_tau2_dl <- function(beta, var, eps = 1e-12) {
  ok <- is.finite(beta) & is.finite(var) & var > 0
  beta_ok <- beta
  beta_ok[!ok] <- NA_real_
  w <- 1 / pmax(var, eps)
  w[!ok] <- NA_real_
  sw <- colSums(w, na.rm = TRUE)
  wy <- colSums(w * beta_ok, na.rm = TRUE)
  mu_fe <- wy / sw
  Q <- colSums(w * (beta_ok - rep(mu_fe, each = nrow(beta)))^2, na.rm = TRUE)
  k <- colSums(ok)
  Q[k <= 1L] <- 0
  C <- sw - colSums(w^2, na.rm = TRUE) / sw
  ifelse(k <= 1L | !(C > eps), 0, pmax(0, (Q - (k - 1)) / C))
}

# Restricted log likelihood for an intercept-only random-effects model, apart
# from constants that do not depend on tau2.  It is deliberately scalar: REML
# is an opt-in path, while the established DL/Wald default remains compiled.
.meta_re_reml_objective <- function(tau2, y, v) {
  w <- 1 / (v + tau2)
  sw <- sum(w)
  if (!is.finite(sw) || sw <= 0) return(-Inf)
  mu <- sum(w * y) / sw
  q <- sum(w * (y - mu)^2)
  -0.5 * (sum(log(v + tau2)) + log(sw) + q)
}

.meta_re_tau2_reml <- function(y, v, eps = 1e-12) {
  v <- pmax(v, eps)
  if (all(v == v[1L])) return(max(0, stats::var(y) - v[1L]))

  # Twice the REML score is y' P^2 y - tr(P), with P the weighted
  # residual projection. P' = -P^2, so BOTH terms decrease with tau2.
  # Bound the score on an interval by evaluating the two terms at
  # opposite ends. This allows multiple maxima without assuming unimodality.
  y <- y - mean(y)
  upper <- sum(y^2)
  if (upper == 0) return(0)
  # Above ||y||^2, y' P^2 y <= ||y||^2 * tr(P) / tau2 < tr(P).
  if (!is.finite(upper)) stop("REML effect range too large. Rescale the data.", call. = FALSE)
  terms <- function(t) {
    w <- 1 / (v + t)
    sw <- sum(w)
    r <- w * (y - sum(w * y) / sw)
    # Sum pair products without subtracting nearly equal large numbers.
    m <- which.max(w)
    rest <- w[-m]
    trace <- (w[m] * sum(rest) + sum(rest * (sw - rest))) / sw
    c(sum(r^2), trace)
  }
  scale <- min(v)
  peaks <- function(lo, hi, left, right) {
    if (left[1L] < right[2L] || right[1L] > left[2L]) return(numeric())
    if (hi - lo <= 1e-10 * (scale + lo)) return((lo + hi) / 2)
    mid <- if (hi > 4 * (lo + scale)) sqrt(lo + scale) * sqrt(hi) else (lo + hi) / 2
    center <- terms(mid)
    c(peaks(lo, mid, left, center), peaks(mid, hi, center, right))
  }
  candidates <- c(0, peaks(0, upper, terms(0), terms(upper)))
  values <- vapply(candidates, .meta_re_reml_objective, numeric(1), y = y, v = v)
  candidates[[which.max(values)]]
}

.meta_re_r_kernel <- function(beta, var, eps, alternative, min_subj,
                              tau2_method, inference) {
  n_sample <- ncol(beta)
  out <- list(
    beta_g = rep(NA_real_, n_sample), var_g = rep(NA_real_, n_sample),
    se_g = rep(NA_real_, n_sample), z_g = rep(NA_real_, n_sample),
    p_g = rep(NA_real_, n_sample), tau2 = rep(NA_real_, n_sample),
    Q = rep(NA_real_, n_sample), I2 = rep(NA_real_, n_sample)
  )
  if (!identical(inference, "wald")) {
    out$t_g <- rep(NA_real_, n_sample)
    out$df <- rep(NA_real_, n_sample)
  }
  tau2_dl <- if (identical(tau2_method, "DL")) .colwise_tau2_dl(beta, var, eps) else NULL
  for (b in seq_len(n_sample)) {
    ok <- is.finite(beta[, b]) & is.finite(var[, b]) & var[, b] > 0
    k <- sum(ok)
    # REML has no identifiable heterogeneity component with one observation;
    # HK also needs its k - 1 residual degrees of freedom even when a caller
    # has lowered min_subjects for the ordinary DL/Wald reducer.
    required <- max(min_subj, if (identical(tau2_method, "REML") || !identical(inference, "wald")) 2L else 1L)
    if (k < required) next
    y <- beta[ok, b]
    v <- pmax(var[ok, b], eps)
    w <- 1 / v
    mu_fe <- sum(w * y) / sum(w)
    q_fe <- if (k > 1L) sum(w * (y - mu_fe)^2) else 0
    tau2 <- if (k <= 1L) {
      0
    } else if (identical(tau2_method, "DL")) {
      tau2_dl[b]
    } else {
      .meta_re_tau2_reml(y, v, eps)
    }
    w_re <- 1 / (v + tau2)
    sw_re <- sum(w_re)
    if (!is.finite(sw_re) || sw_re <= 0) next
    mu <- sum(w_re * y) / sw_re
    var_mu <- 1 / sw_re
    se <- sqrt(var_mu)
    statistic <- mu / se
    out$beta_g[b] <- mu
    out$var_g[b] <- var_mu
    out$se_g[b] <- se
    out$tau2[b] <- tau2
    out$Q[b] <- q_fe
    out$I2[b] <- if (k > 1L && q_fe > eps) max(0, (q_fe - (k - 1)) / q_fe) else 0
    if (identical(inference, "wald")) {
      out$z_g[b] <- statistic
      out$p_g[b] <- .p_from_z(statistic, alternative)
    } else {
      q_re <- sum(w_re * (y - mu)^2)
      scale <- q_re / (k - 1)
      if (identical(inference, "modified_HK")) scale <- max(1, scale)
      se_hk <- sqrt(scale * var_mu)
      out$var_g[b] <- scale * var_mu
      out$se_g[b] <- se_hk
      out$df[b] <- k - 1
      # An unmodified HK scale can be exactly zero.  The mean remains
      # estimable.  Match the usual HK boundary convention: zero over zero
      # is undefined, while a nonzero mean over zero has an infinite statistic.
      if (is.finite(se_hk) && se_hk >= 0) {
        tval <- if (se_hk > 0) mu / se_hk else if (identical(mu, 0)) NA_real_ else sign(mu) * Inf
        out$t_g[b] <- tval
        out$z_g[b] <- .z_from_t(tval, k - 1)
        pval <- .p_from_t(tval, k - 1, alternative)
        out$p_g[b] <- if (is.nan(pval)) NA_real_ else pval
      }
    }
  }
  out
}

core_meta_fe_kernel <- function(beta, var, X = NULL, df = NULL, opts = list()) {
  eps <- opts$eps %||% 1e-12
  alt <- opts$alternative %||% "two.sided"
  min_subj <- opts$min_subjects %||% 2L
  tail <- if (identical(alt, "less")) 1L else if (identical(alt, "greater")) 2L else 0L
  n_eff <- .meta_effective_n(beta, var)
  if (exists("meta_fe_cpp", mode = "function")) { # nocov start
    .set_threads_from_option()
    out <- meta_fe_cpp(beta, var, min_subj = min_subj, eps = eps, tail = tail)
  } else {
    out <- .colwise_fe(beta, var, eps = eps, alternative = alt, min_subj = min_subj)
  } # nocov end
  out$n_eff <- as.numeric(n_eff)
  out
}

core_meta_re_dl_kernel <- function(beta, var, X = NULL, df = NULL, opts = list()) {
  eps <- opts$eps %||% 1e-12
  alt <- opts$alternative %||% "two.sided"
  min_subj <- opts$min_subjects %||% 2L
  tau2_method <- opts$tau2 %||% "DL"
  inference <- opts$inference %||% "wald"
  tail <- if (identical(alt, "less")) 1L else if (identical(alt, "greater")) 2L else 0L
  n_eff <- .meta_effective_n(beta, var)
  if (identical(tau2_method, "DL") && identical(inference, "wald") &&
      exists("meta_re_dl_cpp", mode = "function")) { # nocov start
    .set_threads_from_option()
    out <- meta_re_dl_cpp(beta, var, min_subj = min_subj, eps = eps, tail = tail)
  } else {
    out <- .meta_re_r_kernel(
      beta, var, eps = eps, alternative = alt, min_subj = min_subj,
      tau2_method = tau2_method, inference = inference
    )
  } # nocov end
  out$n_eff <- as.numeric(n_eff)
  out
}

.validate_meta_reg_inputs <- function(beta, var, X) {
  if (!is.matrix(beta) || !is.matrix(var) || !is.matrix(X)) {
    stop("`beta`, `var`, and `X` must be matrices.", call. = FALSE)
  }
  if (!identical(dim(beta), dim(var))) {
    stop("`beta` and `var` must have identical dimensions.", call. = FALSE)
  }
  if (nrow(X) != nrow(beta)) {
    stop("`X` must have one row per subject in `beta`.", call. = FALSE)
  }
  if (ncol(X) < 1L) {
    stop("`X` must contain at least one design column.", call. = FALSE)
  }
  invisible(NULL)
}

.meta_re_reg_dl_r <- function(beta,
                              var,
                              X,
                              min_subj = 2L,
                              eps = 1e-12) {
  .validate_meta_reg_inputs(beta, var, X)

  n_sample <- ncol(beta)
  n_coef <- ncol(X)
  required <- max(as.integer(min_subj), n_coef + 1L)
  finite_design <- rowSums(!is.finite(X)) == 0L

  coef <- matrix(NA_real_, nrow = n_coef, ncol = n_sample)
  se <- matrix(NA_real_, nrow = n_coef, ncol = n_sample)
  tau2 <- rep(NA_real_, n_sample)
  Q <- rep(NA_real_, n_sample)
  df_res <- rep(NA_real_, n_sample)

  for (b in seq_len(n_sample)) {
    y <- beta[, b]
    v <- var[, b]
    ok <- is.finite(y) & is.finite(v) & v > 0 & finite_design
    k <- sum(ok)
    if (k < required) next

    Xok <- X[ok, , drop = FALSE]
    yok <- y[ok]
    vok <- pmax(v[ok], eps)
    wok <- 1 / vok

    if (qr(Xok)$rank < n_coef) next

    G <- crossprod(Xok * sqrt(wok))
    A <- tryCatch(chol2inv(chol(G)), error = function(e) NULL)
    if (is.null(A)) next

    beta_fe <- A %*% crossprod(Xok, wok * yok)
    residual <- yok - drop(Xok %*% beta_fe)
    Qb <- sum(wok * residual^2)
    dfb <- k - n_coef

    # P = W - W X (X' W X)^-1 X' W.  The second W matters:
    # tr(P) = sum(w_i) - sum(w_i^2 x_i' A x_i).
    x_A_x <- rowSums((Xok %*% A) * Xok)
    trace_P <- sum(wok) - sum(wok^2 * x_A_x)
    if (!is.finite(trace_P) || trace_P <= 0) next

    t2 <- max(0, (Qb - dfb) / trace_P)
    wstar <- 1 / (vok + t2)
    Gstar <- crossprod(Xok * sqrt(wstar))
    Astar <- tryCatch(chol2inv(chol(Gstar)), error = function(e) NULL)
    if (is.null(Astar)) next

    coef[, b] <- drop(Astar %*% crossprod(Xok, wstar * yok))
    se[, b] <- sqrt(pmax(diag(Astar), 0))
    tau2[b] <- t2
    Q[b] <- Qb
    df_res[b] <- dfb
  }

  list(coef = coef, se_coef = se, tau2 = tau2, Q = Q, df_res = df_res)
}

core_meta_re_reg_dl_kernel <- function(beta,
                                       var,
                                       X,
                                       df = NULL,
                                       opts = list()) {
  if (is.null(X)) {
    stop("meta:re_reg requires X (subjects x p) in options$X", call. = FALSE)
  }
  .validate_meta_reg_inputs(beta, var, X)
  min_subj <- opts$min_subjects %||% 2L
  eps <- opts$eps %||% 1e-12
  if (exists("meta_re_reg_dl_cpp", mode = "function")) { # nocov start
    .set_threads_from_option()
    meta_re_reg_dl_cpp(beta, var, X, min_subj = min_subj, eps = eps)
  } else {
    .meta_re_reg_dl_r(beta, var, X, min_subj = min_subj, eps = eps)
  } # nocov end
}

.stouffer_fallback <- function(z, weights = NULL, min_subj = 1L) {
  finite_z <- is.finite(z)
  z_clean <- z
  z_clean[!finite_z] <- 0
  if (!is.null(weights)) {
    if (length(weights) == 1L) weights <- rep(weights, nrow(z))
    if (length(weights) != nrow(z)) stop("weights length must equal number of subjects", call. = FALSE)
    active <- finite_z & is.finite(weights) & (weights != 0)
    w_eff <- ifelse(active, weights, 0)
    num <- colSums(z_clean * w_eff)
    den <- sqrt(colSums(w_eff^2))
    k <- colSums(active)
  } else {
    k <- colSums(finite_z)
    num <- colSums(z_clean)
    den <- sqrt(k)
  }
  Z <- num / den
  bad <- k < as.integer(min_subj) | k == 0L | !is.finite(den) | den <= 0
  Z[bad] <- NA_real_
  list(z_g = Z, p_g = .p_from_z(Z))
}

core_stouffer_kernel <- function(beta = NULL, var = NULL, X = NULL, df = NULL, opts = list(), z) {
  w <- opts[["weights"]] %||% NULL
  if (!is.null(w) && (!is.numeric(w) || length(w) != nrow(z) || any(!is.finite(w)))) {
    stop("Stouffer weights must contain one finite number per subject", call. = FALSE)
  }
  if (exists("stouffer_combine_cpp", mode = "function")) { # nocov start
    .set_threads_from_option()
    return(stouffer_combine_cpp(z, weights = w, min_subj = opts$min_subjects %||% 1L))
  } # nocov end
  .stouffer_fallback(z, weights = w, min_subj = opts$min_subjects %||% 1L)
}

.validate_combiner_p <- function(p) {
  if (!is.numeric(p) || any(p < 0 | p > 1, na.rm = TRUE)) {
    stop("Combiner p-values must be in [0, 1] or missing.", call. = FALSE)
  }
}

core_fisher_kernel <- function(beta = NULL, var = NULL, X = NULL, df = NULL, opts = list(), p) {
  if (exists("fisher_combine_cpp", mode = "function")) { # nocov start
    .set_threads_from_option()
    return(fisher_combine_cpp(p, min_subj = opts$min_subjects %||% 1L))
  } # nocov end
  .validate_combiner_p(p)
  k <- colSums(is.finite(p))
  X2 <- -2 * colSums(log(p), na.rm = TRUE)
  dfc <- 2 * k
  bad <- k < as.integer(opts$min_subjects %||% 1L)
  X2[bad] <- NA_real_
  dfc[bad] <- NA_real_
  list(chi2 = X2, df = dfc, p_g = stats::pchisq(X2, dfc, lower.tail = FALSE))
}

.lancaster_fallback <- function(p, dfw, min_subj = 1L) {
  if (length(dfw) != nrow(p)) stop("dfw length must equal number of subjects", call. = FALSE)
  n_cols <- ncol(p)
  X2 <- rep(NA_real_, n_cols)
  dfc <- rep(NA_real_, n_cols)
  k <- colSums(is.finite(p))
  for (j in seq_len(n_cols)) {
    ok <- is.finite(p[, j])
    if (!any(ok)) next
    # Upper-tail quantile keeps tiny p-values finite (1 - p rounds to 1).
    X2[j] <- sum(stats::qchisq(p[ok, j], df = 2 * dfw[ok], lower.tail = FALSE))
    dfc[j] <- 2 * sum(dfw[ok])
  }
  bad <- k < as.integer(min_subj)
  X2[bad] <- NA_real_
  dfc[bad] <- NA_real_
  list(chi2 = X2, df = dfc, p_g = stats::pchisq(X2, dfc, lower.tail = FALSE))
}

core_lancaster_kernel <- function(beta = NULL, var = NULL, X = NULL, df = NULL, opts = list(), p, dfw) {
  w <- as.integer(dfw)
  if (exists("lancaster_combine_cpp", mode = "function")) { # nocov start
    return(lancaster_combine_cpp(p, dfw = w, min_subj = opts$min_subjects %||% 1L))
  } # nocov end
  .validate_combiner_p(p)
  .lancaster_fallback(p, dfw = w, min_subj = opts$min_subjects %||% 1L)
}

.perm_tail_code <- function(alternative) {
  alt <- alternative %||% "two.sided"
  if (!is.character(alt) || length(alt) != 1L || is.na(alt) ||
      !alt %in% c("two.sided", "less", "greater")) {
    stop("options$alternative must be one of \"two.sided\", \"less\", or \"greater\"", call. = FALSE)
  }
  if (identical(alt, "less")) 1L else if (identical(alt, "greater")) 2L else 0L
}

.perm_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(force(expr))
  old <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
  on.exit({
    if (is.null(old)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old, envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expr)
}

.make_sign_matrix <- function(n_subject, n_perm, seed = NULL, include_observed = TRUE) {
  n_perm <- as.integer(n_perm)
  if (!is.finite(n_perm) || n_perm < 1L) stop("options$n_perm must be a positive integer", call. = FALSE)
  out <- .perm_with_seed(seed, {
    matrix(sample.int(2L, n_perm * n_subject, replace = TRUE), nrow = n_perm, ncol = n_subject)
  })
  out[out == 1L] <- -1L
  out[out == 2L] <- 1L
  if (isTRUE(include_observed)) out[1L, ] <- 1L
  storage.mode(out) <- "integer"
  out
}

.make_group_matrix <- function(group, n_perm, seed = NULL, include_observed = TRUE) {
  g <- .perm_validate_group(group)
  n_perm <- as.integer(n_perm)
  if (!is.finite(n_perm) || n_perm < 1L) stop("options$n_perm must be a positive integer", call. = FALSE)
  out <- .perm_with_seed(seed, {
    t(replicate(n_perm, sample(g), simplify = TRUE))
  })
  if (isTRUE(include_observed)) out[1L, ] <- g
  storage.mode(out) <- "integer"
  out
}

.perm_validate_group <- function(group, n_subject = NULL, context = "perm:twosample") {
  if (!is.numeric(group) || is.object(group) || any(!is.finite(group)) ||
      any(group != as.integer(group)) || !all(group %in% c(0, 1))) {
    stop(context, " group must be a finite integer 0/1 vector", call. = FALSE)
  }
  g <- as.integer(group)
  if (!is.null(n_subject) && length(g) != n_subject) {
    stop(context, " group has length ", length(g), " but there are ", n_subject, " subjects", call. = FALSE)
  }
  if (sum(g == 0L) < 2L || sum(g == 1L) < 2L) {
    stop(context, " requires at least two subjects in each group", call. = FALSE)
  }
  g
}

.perm_validate_matrix <- function(x, values, n_subject, name, context) {
  if (!is.matrix(x) || !is.numeric(x) || is.object(x) ||
      ncol(x) != n_subject || nrow(x) < 1L || any(!is.finite(x)) ||
      any(x != as.integer(x)) || !all(x %in% values)) {
    stop(context, " ", name, " must be a nonempty numeric matrix with ",
         n_subject, " columns and entries ", paste(values, collapse = "/"), call. = FALSE)
  }
  storage.mode(x) <- "integer"
  x
}

.perm_validate_beta <- function(beta, context) {
  if (!is.matrix(beta) || !is.numeric(beta) || any(is.infinite(beta))) {
    stop(context, " outcomes must be finite, NA or NaN.", call. = FALSE)
  }
  beta
}

.perm_min_count <- function(x, max_n, name, context, minimum = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != as.integer(x) ||
      x < minimum || x > max_n) {
    stop(context, " options$", name, " must be an integer from ", minimum, " through ", max_n, call. = FALSE)
  }
  as.integer(x)
}

# Translation leaves all permutation t statistics unchanged while avoiding
# catastrophic cancellation in uncentered sum-of-squares calculations.
.perm_center_columns <- function(beta) {
  center <- beta[1L, ]
  for (j in which(is.na(center))) {
    i <- which(!is.na(beta[, j]))[1L]
    if (!is.na(i)) center[j] <- beta[i, j]
  }
  sweep(beta, 2L, center, "-")
}

.infer_two_sample_group <- function(X, opts = list(), context = "perm:twosample") {
  group <- opts[["group"]] %||% NULL
  if (!is.null(group)) {
    f <- as.factor(group)
    if (nlevels(f) != 2L) stop("options$group must contain exactly two groups", call. = FALSE)
    return(as.integer(f) - 1L)
  }
  if (is.null(X)) stop(context, " requires X or options$group", call. = FALSE)
  term <- opts$term %||% NULL
  j <- if (is.null(term)) {
    ncol(X)
  } else if (is.character(term)) {
    match(term, colnames(X))
  } else {
    as.integer(term)
  }
  if (length(j) != 1L || is.na(j) || j < 1L || j > ncol(X)) {
    stop("options$term must identify one column of the model matrix", call. = FALSE)
  }
  x <- X[, j]
  if (any(!is.finite(x))) {
    stop(context, " requires finite values in the tested design column", call. = FALSE)
  }
  ux <- sort(unique(x))
  if (length(ux) != 2L) {
    stop(context, " expects the tested design column to have exactly two finite values", call. = FALSE)
  }
  as.integer(x == ux[2L])
}

.add_parametric_p_from_t <- function(res, alternative = "two.sided") {
  tval <- as.numeric(res$t_g)
  df <- as.numeric(res$df)
  alt <- alternative %||% "two.sided"
  p <- if (identical(alt, "greater")) {
    stats::pt(tval, df = df, lower.tail = FALSE)
  } else if (identical(alt, "less")) {
    stats::pt(tval, df = df, lower.tail = TRUE)
  } else {
    2 * stats::pt(-abs(tval), df = df)
  }
  res$p_g <- p
  res
}

# Decide whether row 1 of a permutation matrix is the identity (observed)
# relabelling. The identity row is excluded from the null set so that the
# observed statistic is never double counted: p = (1 + #{null >= obs}) /
# (1 + n_null).
.perm_first_row_is_identity <- function(mat, identity_row, generated, include_observed) {
  if (generated) return(isTRUE(include_observed))
  nrow(mat) >= 1L && identical(as.integer(mat[1L, ]), as.integer(identity_row))
}

core_perm_onesample_kernel <- function(beta, var = NULL, X = NULL, df = NULL, opts = list()) {
  if (is.null(beta)) stop("perm:onesample requires beta", call. = FALSE)
  beta <- .perm_validate_beta(beta, "perm:onesample")
  min_subj <- .perm_min_count(opts$min_subjects %||% 2L, nrow(beta), "min_subjects", "perm:onesample")
  n_perm <- opts$n_perm %||% 5000L
  include_observed <- opts$include_observed %||% FALSE
  generated <- is.null(opts$signs)
  signs <- opts$signs %||% .make_sign_matrix(
    n_subject = nrow(beta),
    n_perm = n_perm,
    seed = opts$seed %||% NULL,
    include_observed = include_observed
  )
  signs <- .perm_validate_matrix(signs, c(-1L, 1L), nrow(beta), "options$signs", "perm:onesample")
  skip_first <- .perm_first_row_is_identity(signs, rep(1L, nrow(beta)), generated, include_observed)
  if (nrow(signs) - as.integer(skip_first) < 1L) {
    stop("perm:onesample needs at least one null sign flip", call. = FALSE)
  }
  opts$min_subjects <- min_subj
  tail <- .perm_tail_code(opts$alternative %||% "two.sided")
  spatial <- .perm_spatial_options(opts, n_subject = nrow(beta))
  if (!is.null(spatial)) {
    res <- .perm_onesample_spatial(beta, signs, skip_first, opts, spatial)
    return(.add_parametric_p_from_t(res, opts$alternative %||% "two.sided"))
  }
  if (exists("perm_onesample_t_cpp", mode = "function")) { # nocov start
    .set_threads_from_option()
    res <- perm_onesample_t_cpp(
      beta,
      signs,
      tail = tail,
      min_subj = min_subj,
      skip_first = skip_first
    )
  } else {
    stop("perm:onesample requires compiled C++ support", call. = FALSE)
  } # nocov end
  .add_parametric_p_from_t(res, opts$alternative %||% "two.sided")
}

core_perm_twosample_kernel <- function(beta, var = NULL, X = NULL, df = NULL, opts = list()) {
  if (is.null(beta)) stop("perm:twosample requires beta", call. = FALSE)
  beta <- .perm_validate_beta(beta, "perm:twosample")
  group <- .perm_validate_group(.infer_two_sample_group(X, opts), nrow(beta))
  min_group <- .perm_min_count(opts$min_group %||% 2L, min(sum(group == 0L), sum(group == 1L)), "min_group", "perm:twosample", minimum = 2L)
  n_perm <- opts$n_perm %||% 5000L
  include_observed <- opts$include_observed %||% TRUE
  generated <- is.null(opts$group_mat)
  group_mat <- opts$group_mat %||% .make_group_matrix(
    group = group,
    n_perm = n_perm,
    seed = opts$seed %||% NULL,
    include_observed = include_observed
  )
  group_mat <- .perm_validate_matrix(group_mat, c(0L, 1L), nrow(beta), "options$group_mat", "perm:twosample")
  if (any(rowSums(group_mat) != sum(group))) {
    stop("perm:twosample options$group_mat must preserve the observed group sizes", call. = FALSE)
  }
  skip_first <- .perm_first_row_is_identity(group_mat, group, generated, include_observed)
  if (nrow(group_mat) - as.integer(skip_first) < 1L) {
    stop("perm:twosample needs at least one null relabelling", call. = FALSE)
  }
  tail <- .perm_tail_code(opts$alternative %||% "two.sided")
  centered <- .perm_center_columns(beta)
  if (exists("perm_twosample_t_cpp", mode = "function")) { # nocov start
    .set_threads_from_option()
    # The observed statistic is always computed from the true labelling
    # `group`, never from row 1 of `group_mat`.
    res <- perm_twosample_t_cpp(
      centered,
      group_mat,
      group = as.integer(group),
      tail = tail,
      welch = identical((opts$variance %||% "welch"), "welch"),
      min_group = min_group,
      skip_first = skip_first
    )
  } else {
    stop("perm:twosample requires compiled C++ support", call. = FALSE)
  } # nocov end
  .add_parametric_p_from_t(res, opts$alternative %||% "two.sided")
}

# Signed normal-equivalent of a t statistic: the z with the same one-tail
# probability, computed on the log scale so it stays finite in the far tail.
.z_from_t <- function(t, df) {
  z <- -stats::qnorm(stats::pt(-abs(t), df, log.p = TRUE), log.p = TRUE) * sign(t)
  # Preserve an infinite statistic as an infinite normal-equivalent.  This is
  # relevant at the exact zero-variance HK boundary; NA/NaN inputs remain
  # undefined rather than being silently turned into evidence.
  z[is.na(t) | is.nan(t) | !is.finite(df)] <- NA_real_
  z
}

# Parametric Welch two-sample t test per column of `beta` [subjects x samples].
# The effect is mean(group == 1) - mean(group == 0), i.e. second level minus
# first level, matching stats::t.test(y[g == 1], y[g == 0], var.equal = FALSE).
# Non-finite subjects are dropped per sample; samples with fewer than
# `min_group` finite subjects in either group are NA.
core_ttest_welch_kernel <- function(beta, var = NULL, X = NULL, df = NULL, opts = list()) {
  if (is.null(beta)) stop("ttest:welch requires beta", call. = FALSE)
  group <- .infer_two_sample_group(X, opts, context = "ttest:welch")
  if (length(group) != nrow(beta)) {
    stop(sprintf("ttest:welch: group has length %d but there are %d subjects.",
                 length(group), nrow(beta)), call. = FALSE)
  }
  if (anyNA(group)) stop("ttest:welch: group labels must not be missing.", call. = FALSE)
  min_group <- max(2L, as.integer(opts$min_group %||% 2L))
  alt <- opts$alternative %||% "two.sided"
  ok <- is.finite(beta)
  y <- beta
  y[!ok] <- 0
  moments <- function(rows) {
    n <- colSums(ok[rows, , drop = FALSE])
    m <- colSums(y[rows, , drop = FALSE]) / n
    dev <- y[rows, , drop = FALSE] - rep(m, each = length(rows))
    dev[!ok[rows, , drop = FALSE]] <- 0
    v <- colSums(dev * dev) / (n - 1)
    list(n = n, m = m, v = v)
  }
  g0 <- moments(which(group == 0L))
  g1 <- moments(which(group == 1L))
  a0 <- g0$v / g0$n
  a1 <- g1$v / g1$n
  se2 <- a0 + a1
  est <- g1$m - g0$m
  dfw <- se2^2 / (a0^2 / (g0$n - 1) + a1^2 / (g1$n - 1))
  bad <- g0$n < min_group | g1$n < min_group | !is.finite(se2) | se2 <= 0
  se <- sqrt(se2)
  tval <- est / se
  est[g0$n < min_group | g1$n < min_group] <- NA_real_
  se[bad] <- NA_real_
  se2[bad] <- NA_real_
  tval[bad] <- NA_real_
  dfw[bad] <- NA_real_
  list(
    beta_g = est,
    var_g = se2,
    se_g = se,
    t_g = tval,
    df = dfw,
    z_g = .z_from_t(tval, dfw),
    p_g = .p_from_t(tval, dfw, alt),
    n0 = as.numeric(g0$n),
    n1 = as.numeric(g1$n)
  )
}

register_core_reducers <- function() {
  register_reducer(
    name = "meta:fe",
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_meta_fe_kernel(beta, var, X, df, opts),
    requires = c("beta", "var"),
    provides = c("beta_g", "var_g", "se_g", "z_g", "p_g", "Q", "I2", "n_eff"),
    options_schema = list(
      eps = NULL,
      min_subjects = NULL,
      alternative = c("two.sided", "less", "greater")
    ),
    model_contract = list(
      uses_X = FALSE,
      estimands = "intercept",
      weight_mode = "inverse_variance",
      missingness = "samplewise",
      synthetic_variance = "forbid",
      deletion = "closed_form"
    ),
    diagnostics = list(
      fun = .diagnose_meta_fe_block,
      capabilities = c("prediction", "surprise", "coefficient_deletion", "statistic_deletion"),
      modes = "exact"
    )
  )
  register_reducer(
    name = "meta:re",
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_meta_re_dl_kernel(beta, var, X, df, opts),
    requires = c("beta", "var"),
    provides = c("beta_g", "var_g", "se_g", "z_g", "p_g", "tau2", "Q", "I2", "n_eff"),
    options_schema = list(
      tau2 = c("DL", "REML"),
      inference = c("wald", "HK", "modified_HK"),
      eps = NULL,
      min_subjects = NULL,
      alternative = c("two.sided", "less", "greater")
    ),
    optional_provides = c("t_g", "df"),
    model_contract = list(
      uses_X = FALSE,
      estimands = "intercept",
      weight_mode = "inverse_variance",
      missingness = "samplewise",
      synthetic_variance = "forbid",
      deletion = "tau2_fixed_full"
    ),
    diagnostics = list(
      fun = .diagnose_meta_re_block,
      capabilities = c("prediction", "surprise", "coefficient_deletion", "statistic_deletion"),
      modes = c("tau2_fixed_full", "tau2_refit_exact")
    )
  )
  register_reducer(
    name = "meta:fe_reg",
    subject_options = c(X = 1L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) {
      if (is.null(X)) stop("meta:fe_reg requires X (subjects x p) in options$X", call. = FALSE)
      .validate_meta_reg_inputs(beta, var, X)
      eps <- opts$eps %||% 1e-12
      min_subj <- as.integer(opts$min_subjects %||% 2L)
      if (exists("meta_fe_reg_cpp", mode = "function")) { # nocov start
        .set_threads_from_option()
        res <- meta_fe_reg_cpp(beta, var, X, min_subj = min_subj, eps = eps)
      } else {
        S <- nrow(beta); B <- ncol(beta); pcols <- ncol(X)
        required <- max(min_subj, pcols + 1L)
        coef <- matrix(NA_real_, pcols, B)
        se   <- matrix(NA_real_, pcols, B)
        Q    <- rep(NA_real_, B)
        df_res <- rep(NA_real_, B)
        for (b in seq_len(B)) {
          y <- beta[, b]
          ok <- is.finite(y) & is.finite(var[, b]) & var[, b] > 0 &
            rowSums(!is.finite(X)) == 0L
          if (sum(ok) < required) next
          Xok <- X[ok, , drop = FALSE]
          wok <- 1 / pmax(var[ok, b], eps)
          yok <- y[ok]
          G <- crossprod(Xok * sqrt(wok), Xok * sqrt(wok))
          A <- tryCatch(solve(G), error = function(e) NULL)
          if (is.null(A)) next
          bh <- A %*% crossprod(Xok * wok, yok)
          r <- yok - as.vector(Xok %*% bh)
          Q[b] <- sum(wok * r * r)
          df_res[b] <- sum(ok) - pcols
          coef[, b] <- as.vector(bh)
          se[, b] <- sqrt(pmax(diag(A), 0))
        }
        res <- list(coef = coef, se_coef = se, Q = Q, df_res = df_res)
      } # nocov end
      .add_meta_reg_z_p(res)
    },
    requires = c("beta", "var", "X"),
    provides = c("coef", "se_coef", "z_coef", "p_coef", "Q", "df_res"),
    options_schema = list(eps = NULL, min_subjects = NULL, X = NULL),
    model_contract = list(
      uses_X = TRUE,
      estimands = "linear",
      weight_mode = "inverse_variance",
      missingness = "samplewise",
      synthetic_variance = "forbid",
      deletion = "hat_matrix"
    ),
    diagnostics = list(
      fun = .diagnose_meta_fe_reg_block,
      capabilities = c("prediction", "surprise", "leverage", "coefficient_deletion", "statistic_deletion"),
      modes = "exact"
    )
  )
  register_reducer(
    name = "meta:re_reg",
    subject_options = c(X = 1L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) {
      .add_meta_reg_z_p(core_meta_re_reg_dl_kernel(beta, var, X, df, opts))
    },
    requires = c("beta", "var", "X"),
    provides = c("coef", "se_coef", "z_coef", "p_coef", "tau2", "Q", "df_res"),
    options_schema = list(eps = NULL, min_subjects = NULL, X = NULL),
    model_contract = list(
      uses_X = TRUE,
      estimands = "linear",
      weight_mode = "inverse_variance",
      missingness = "samplewise",
      synthetic_variance = "forbid",
      deletion = "tau2_fixed_full"
    ),
    diagnostics = list(
      fun = .diagnose_meta_re_reg_block,
      capabilities = c("prediction", "surprise", "leverage", "coefficient_deletion", "statistic_deletion"),
      modes = c("tau2_fixed_full", "tau2_refit_exact")
    )
  )
  register_reducer(
    name = "combine:stouffer",
    subject_options = c(weights = 1L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_stouffer_kernel(beta, var, X, df, opts, z = z),
    requires = c("z"),
    provides = c("z_g", "p_g"),
    options_schema = list(min_subjects = NULL, weights = NULL),
    model_contract = list(
      uses_X = FALSE,
      estimands = "none",
      weight_mode = "evidence",
      missingness = "samplewise",
      synthetic_variance = "allow_effect_only",
      deletion = "unsupported"
    )
  )
  register_reducer(
    name = "combine:fisher",
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_fisher_kernel(beta, var, X, df, opts, p = p),
    requires = c("p"),
    provides = c("p_g", "chi2", "df"),
    options_schema = list(min_subjects = NULL),
    model_contract = list(
      uses_X = FALSE,
      estimands = "none",
      weight_mode = "evidence",
      missingness = "samplewise",
      synthetic_variance = "allow_effect_only",
      deletion = "unsupported"
    )
  )
  register_reducer(
    name = "combine:lancaster",
    subject_options = c(dfw = 1L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_lancaster_kernel(beta, var, X, df, opts, p = p, dfw = opts$dfw),
    requires = c("p"),
    provides = c("p_g", "chi2", "df"),
    options_schema = list(min_subjects = NULL, dfw = NULL),
    model_contract = list(
      uses_X = FALSE,
      estimands = "none",
      weight_mode = "evidence",
      missingness = "samplewise",
      synthetic_variance = "allow_effect_only",
      deletion = "unsupported"
    )
  )

  register_reducer(
    name = "perm:onesample",
    subject_options = c(signs = 2L, spatial = 0L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_perm_onesample_kernel(beta, var, X, df, opts),
    requires = c("beta"),
    provides = c("beta_g", "se_g", "t_g", "df", "p_g", "p_perm", "p_fwer"),
    optional_provides = c("z_g", "n_eff", "tfce", "p_tfce_fwer", "cluster_id", "p_cluster_fwer"),
    uses_space = TRUE,
    options_schema = list(
      alternative = c("two.sided", "less", "greater"),
      n_perm = NULL,
      include_observed = NULL,
      signs = NULL,
      seed = NULL,
      min_subjects = NULL,
      spatial = NULL,
      # The spatial helper supplies and validates these defaults. Keeping them
      # undeclared-as-enums avoids inserting `spatial_stat` before `spatial`,
      # whose legacy `$` lookup would otherwise partially match it.
      spatial_stat = NULL,
      tfce_H = NULL,
      tfce_E = NULL,
      tfce_dh = NULL,
      cluster_threshold = NULL,
      cluster_p = NULL,
      cluster_stat = NULL,
      connectivity = NULL,
      threads = NULL,
      space = NULL
    ),
    model_contract = list(
      uses_X = FALSE,
      estimands = "intercept",
      weight_mode = "unweighted",
      missingness = "samplewise",
      synthetic_variance = "allow_effect_only",
      deletion = "unsupported"
    )
  )

  register_reducer(
    name = "perm:twosample",
    subject_options = c(group = 1L, group_mat = 2L, X = 1L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_perm_twosample_kernel(beta, var, X, df, opts),
    requires = c("beta", "X"),
    provides = c("beta_g", "se_g", "t_g", "df", "p_g", "p_perm", "p_fwer"),
    options_schema = list(
      alternative = c("two.sided", "less", "greater"),
      variance = c("welch", "pooled"),
      n_perm = NULL,
      include_observed = NULL,
      group_mat = NULL,
      seed = NULL,
      min_group = NULL,
      group = NULL,
      term = NULL,
      X = NULL
    ),
    model_contract = list(
      uses_X = TRUE,
      estimands = "linear",
      weight_mode = "unweighted",
      missingness = "samplewise",
      synthetic_variance = "allow_effect_only",
      deletion = "unsupported"
    )
  )

  register_reducer(
    name = "ttest:welch",
    subject_options = c(group = 1L, X = 1L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) core_ttest_welch_kernel(beta, var, X, df, opts),
    requires = c("beta", "X"),
    provides = c("beta_g", "var_g", "se_g", "t_g", "df", "z_g", "p_g", "n0", "n1"),
    options_schema = list(
      alternative = c("two.sided", "less", "greater"),
      min_group = NULL,
      group = NULL,
      term = NULL,
      X = NULL
    ),
    model_contract = list(
      uses_X = TRUE,
      estimands = "linear",
      weight_mode = "unweighted",
      missingness = "samplewise",
      synthetic_variance = "allow_effect_only",
      deletion = "unsupported"
    )
  )

  # OLS across subjects per sample (voxelwise)
  register_reducer(
    name = "ols:voxelwise",
    subject_options = c(X = 1L),
    fun = function(beta, var, X, z, p, df, df1, df2, opts) {
      if (is.null(X)) stop("ols:voxelwise requires X (subjects x p) in options$X or via formula", call. = FALSE)
      ret <- opts$return_cov %||% "none"
      if (!ret %in% c("none", "tri")) stop("options$return_cov must be 'none' or 'tri'", call. = FALSE)
      res <- ols_voxelwise_cpp(
        beta, X,
        return_cov_tri = identical(ret, "tri"),
        min_obs = opts$min_subjects %||% NULL
      )
      # add t and p for coefficients; exact zero SE is undefined (consistent with ttest:welch / perm)
      tmat <- res$coef / res$se_coef
      tmat[!is.finite(res$se_coef) | res$se_coef <= 0] <- NA_real_
      dfv <- matrix(res$df_res, nrow = nrow(tmat), ncol = ncol(tmat), byrow = TRUE)
      pmat <- 2 * stats::pt(-abs(tmat), df = dfv)
      res$t_coef <- tmat
      res$p_coef <- pmat
      res
    },
    requires = c("beta", "X"),
    provides = c("coef", "se_coef", "t_coef", "p_coef", "sigma2", "df_res", "n_obs", "cov_tri"),
    options_schema = list(return_cov = c("none", "tri"), min_subjects = NULL, X = NULL),
    model_contract = list(
      uses_X = TRUE,
      estimands = "linear",
      weight_mode = "unweighted",
      missingness = "samplewise",
      synthetic_variance = "allow_effect_only",
      deletion = "hat_matrix"
    ),
    diagnostics = list(
      fun = .diagnose_ols_block,
      capabilities = c("prediction", "surprise", "leverage", "coefficient_deletion", "statistic_deletion"),
      modes = "exact"
    ),
    frame_fun = .fit_frame_ols_block
  )
}

# R implementation of the voxelwise OLS kernel (no compiled override exists).
#
# Performs per-sample (voxel) listwise deletion: subjects whose effect is
# non-finite at a given sample are dropped for that sample only, and the model
# is refit on the remaining rows. Samples with fewer than `min_obs` finite
# observations (default p + 1, the minimum for a residual df) cannot be
# estimated and are returned as NA. The per-sample finite count is returned in
# `n_obs` so callers can audit effective sample size, and a single summary
# warning is emitted when any sample had non-finite subjects.
ols_voxelwise_cpp <- function(beta, X, return_cov_tri = FALSE, min_obs = NULL) {
  # beta: subjects x samples; X: subjects x p
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X))) {
    stop("ols:voxelwise design matrix X must be a finite numeric matrix.", call. = FALSE)
  }
  N <- nrow(beta); B <- ncol(beta); p <- ncol(X)
  # At least p + 1 observations are needed for a positive residual df; an
  # exactly-determined fit has no error estimate and must not be reported.
  min_obs <- if (is.null(min_obs)) p + 1L else max(as.integer(min_obs), p + 1L)
  qr_prep <- function(Xm) {
    q <- qr(Xm)
    if (q$rank < ncol(Xm)) return(NULL)
    R <- qr.R(q)
    Rinv <- tryCatch(backsolve(R, diag(ncol(Xm))), error = function(e) NULL)
    if (is.null(Rinv) || any(!is.finite(Rinv))) return(NULL)
    A_piv <- tcrossprod(Rinv)
    inv_piv <- order(q$pivot)
    A <- A_piv[inv_piv, inv_piv, drop = FALSE]
    list(qr = q, A = A)
  }
  prep_full <- if (N >= p) qr_prep(X) else NULL
  coef <- matrix(NA_real_, nrow = p, ncol = B)
  se   <- matrix(NA_real_, nrow = p, ncol = B)
  sigma2 <- rep(NA_real_, B)
  df_res <- rep(NA_real_, B)
  n_obs  <- rep(0L, B)
  if (return_cov_tri) {
    L <- p * (p + 1) / 2
    cov_tri <- matrix(NA_real_, nrow = L, ncol = B)
  } else {
    cov_tri <- NULL
  }
  pack_tri <- function(S, s2) {
    out <- numeric(length = p * (p + 1) / 2)
    t <- 1L
    for (i in seq_len(p)) {
      for (j in i:p) {
        out[t] <- s2 * S[i, j]
        t <- t + 1L
      }
    }
    out
  }
  # Samples with every subject finite share the full design: fit them in one
  # QR matrix step. The loop below handles only samples with missing subjects.
  complete <- colSums(!is.finite(beta)) == 0L
  n_obs[complete] <- N
  batch <- !is.null(prep_full) && N >= min_obs && any(complete)
  if (batch) {
    idx <- which(complete)
    Yc <- beta[, idx, drop = FALSE]
    bh <- qr.coef(prep_full$qr, Yc)
    if (!is.matrix(bh)) bh <- matrix(bh, nrow = p, ncol = length(idx))
    A_full <- prep_full$A
    s2 <- colSums((Yc - X %*% bh)^2) / (N - p)
    coef[, idx] <- bh
    se[, idx] <- sqrt(pmax(outer(diag(A_full), s2), 0))
    sigma2[idx] <- s2
    df_res[idx] <- N - p
    if (!is.null(cov_tri)) cov_tri[, idx] <- outer(pack_tri(A_full, 1), s2)
  }
  for (b in seq_len(B)) {
    if (batch && complete[b]) next
    y <- beta[, b]
    ok <- is.finite(y)
    nb <- sum(ok)
    n_obs[b] <- nb
    if (nb < min_obs) next
    if (nb == N) {
      prep <- prep_full; Xb <- X; yb <- y
    } else {
      Xb <- X[ok, , drop = FALSE]; yb <- y[ok]
      prep <- qr_prep(Xb)
    }
    if (is.null(prep)) next
    bh <- as.numeric(qr.coef(prep$qr, yb))
    if (any(!is.finite(bh))) next
    r <- as.numeric(yb - Xb %*% bh)
    dff <- nb - p
    if (dff < 1) next
    s2 <- sum(r * r) / dff
    A <- prep$A
    coef[, b] <- bh
    se[, b] <- sqrt(pmax(diag(A) * s2, 0))
    sigma2[b] <- s2
    df_res[b] <- dff
    if (!is.null(cov_tri)) cov_tri[, b] <- pack_tri(A, s2)
  }
  n_reduced <- sum(n_obs < N)
  if (n_reduced > 0L) {
    n_dropped <- sum(n_obs < min_obs)
    warning(sprintf(
      "ols:voxelwise: %d of %d samples had non-finite subjects (per-voxel listwise deletion); %d had fewer than %d finite observations and were set to NA.",
      n_reduced, B, n_dropped, min_obs
    ), call. = FALSE)
  }
  out <- list(coef = coef, se_coef = se, sigma2 = sigma2, df_res = df_res, n_obs = as.numeric(n_obs))
  if (!is.null(cov_tri)) out$cov_tri <- cov_tri
  out
}
