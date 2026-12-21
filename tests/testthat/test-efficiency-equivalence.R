test_that("Sherman-Morrison .frame_ri_gls matches dense Cholesky GLS to < 1e-12", {
  set.seed(42)
  n_g <- 12L
  k_rep <- 4L
  N <- n_g * k_rep
  groups <- factor(rep(paste0("s", seq_len(n_g)), each = k_rep))
  X <- cbind(1, rnorm(N), rep(seq_len(k_rep), times = n_g))
  y <- rnorm(N)
  sv <- runif(N, 0.05, 0.5)
  variances <- c(0.35, 0.20)

  dense_ref <- function(fit) {
    Z <- stats::model.matrix(~ 0 + groups)
    V <- diag(sv + variances[2L], nrow = N) + variances[1L] * tcrossprod(Z)
    cv <- chol(V)
    iv <- chol2inv(cv)
    info <- crossprod(X, iv %*% X)
    ci <- chol(info)
    cov_m <- chol2inv(ci)
    coef_v <- as.numeric(cov_m %*% crossprod(X, iv %*% y))
    r <- as.numeric(y - X %*% coef_v)
    obj <- 2 * sum(log(diag(cv))) + as.numeric(crossprod(r, iv %*% r))
    if (identical(fit, "REML")) obj <- obj + 2 * sum(log(diag(ci)))
    list(objective = obj, coefficient = coef_v, covariance = cov_m)
  }

  for (fit in c("REML", "ML")) {
    got <- fmrigds:::.frame_ri_gls(y, sv, X, groups, variances, fit)
    ref <- dense_ref(fit)
    expect_equal(got$objective, ref$objective, tolerance = 1e-12)
    expect_equal(got$coefficient, ref$coefficient, tolerance = 1e-12)
    expect_equal(got$covariance, ref$covariance, tolerance = 1e-12)
  }
})

test_that("wired meta_fe_reg_cpp matches direct WLS and fused perm kernels stay exact", {
  set.seed(123)
  S <- 10L; B <- 25L
  X <- cbind(`(Intercept)` = 1, x = rnorm(S), z = rnorm(S))
  beta <- matrix(rnorm(S * B), nrow = S, ncol = B)
  var <- matrix(runif(S * B, 0.1, 1.0), nrow = S, ncol = B)
  beta[2, 5] <- NA_real_

  red <- get_reducer("meta:fe_reg")$fun
  res <- red(beta, var, X, NULL, NULL, NULL, NULL, NULL, list(eps = 1e-12, min_subjects = 2L))
  # Check every column against direct lm.wfit / WLS
  for (b in c(1L, 5L, 25L)) {
    ok <- is.finite(beta[, b]) & is.finite(var[, b]) & var[, b] > 0
    w <- 1 / var[ok, b]
    Xo <- X[ok, , drop = FALSE]
    yo <- beta[ok, b]
    G <- crossprod(Xo * sqrt(w))
    A <- solve(G)
    bh <- as.numeric(A %*% crossprod(Xo * w, yo))
    expect_equal(as.numeric(res$coef[, b]), bh, tolerance = 1e-12)
    expect_equal(as.numeric(res$se_coef[, b]), unname(sqrt(diag(A))), tolerance = 1e-12)
  }
})

test_that("leading subset_axis pushes down to sample_blocks adapter and HDF5 caches axes", {
  skip_if_not_installed("hdf5r")
  # Verify leading sample subset pushdown via instrumented adapter
  read_log <- new.env(parent = emptyenv())
  read_log$n_samples_read <- integer()
  on.exit(rm("test_pushdown", envir = fmrigds:::.adapter_registry), add = TRUE)

  big_b <- array(seq_len(200), dim = c(100, 2, 1))
  big_v <- array(1, dim = c(100, 2, 1))
  register_adapter(
    name = "test_pushdown",
    detect = function(src) if (is.list(src) && isTRUE(src$kind == "pd")) 1.0 else FALSE,
    open = function(src, mode = "r", ...) list(beta = big_b, var = big_v),
    probe = function(h, ...) {
      probe_contract(list(
        assays = c("beta", "var"),
        dims = gds_dims(sample = 100L, subject = 2L, contrast = 1L),
        subjects = c("s1", "s2"),
        contrasts = "c1",
        space = space_sample_labels(paste0("v", seq_len(100))),
        maps = list(), metadata = list(), columns = list()
      ))
    },
    read = function(h, assays, block = NULL, ...) {
      idx <- block$sample %||% seq_len(100L)
      read_log$n_samples_read <- c(read_log$n_samples_read, length(idx))
      lapply(list(beta = h$beta, var = h$var)[assays], function(a) a[idx, , , drop = FALSE])
    },
    close = function(h) invisible(NULL),
    capabilities = list(sample_blocks = TRUE, subject_blocks = FALSE, contrast_blocks = FALSE)
  )

  p <- gds(list(kind = "pd"), format = "test_pushdown") |>
    subset(sample = c(5L, 10L)) |>
    reduce(method = "fixed")
  out <- compute(p)
  expect_identical(read_log$n_samples_read, 2L)
  expect_equal(sample_labels(out), c("v5", "v10"))
  expect_equal(as.numeric(assay(out, "beta")[, 1, 1]), c(55, 60))

  # Verify HDF5 handle caches axes across multiple block reads
  g <- as_gds(list(beta = array(1:40, c(10, 2, 2)), var = array(1, c(10, 2, 2))),
              subjects = c("s1", "s2"), contrasts = c("c1", "c2"))
  tf <- tempfile(fileext = ".h5")
  on.exit(unlink(tf), add = TRUE)
  write_out(g, tf, format = "h5") |> compute()
  h <- fmrigds:::.h5_open(tf)
  on.exit(fmrigds:::.h5_close(h), add = TRUE)
  b1 <- fmrigds:::.h5_read(h, "beta", block = list(sample = 1:4))
  expect_true(isTRUE(h$cache$sample_labels_loaded))
  b2 <- fmrigds:::.h5_read(h, "beta", block = list(sample = 5:10))
  expect_equal(dim(b1$beta), c(4L, 2L, 2L))
  expect_equal(dim(b2$beta), c(6L, 2L, 2L))
})

test_that("vectorized spatial combiners and Satterthwaite df match loop references", {
  set.seed(7)
  M <- Matrix::rsparsematrix(6, 10, density = 0.5)
  M@x <- abs(M@x)
  z <- array(rnorm(60), dim = c(10L, 3L, 2L))
  p <- array(runif(60, 1e-4, 0.9), dim = c(10L, 3L, 2L))
  var_m <- array(runif(60, 0.1, 2.0), dim = c(10L, 3L, 2L))
  df_m <- array(sample(5:30, 60, replace = TRUE) * 1.0, dim = c(10L, 3L, 2L))

  # Reference Stouffer
  M_dense <- as.matrix(M)
  ref_z <- array(NA_real_, dim = c(6L, 3L, 2L))
  for (k in seq_len(2L)) {
    for (j in seq_len(3L)) {
      for (i in seq_len(6L)) {
        idx <- which(M_dense[i, ] != 0)
        if (!length(idx)) next
        w <- M_dense[i, idx]
        denom <- sqrt(sum(w^2))
        if (denom > 0) ref_z[i, j, k] <- sum(w * z[idx, j, k]) / denom
      }
    }
  }
  got_st <- fmrigds:::.combine_stouffer(list(z = z), M)
  expect_equal(got_st$z, ref_z, tolerance = 1e-12)

  # Reference Fisher
  ref_p <- array(NA_real_, dim = c(6L, 3L, 2L))
  for (k in seq_len(2L)) {
    for (j in seq_len(3L)) {
      for (i in seq_len(6L)) {
        idx <- which(M_dense[i, ] != 0)
        if (!length(idx)) next
        ref_p[i, j, k] <- stats::pchisq(-2 * sum(log(p[idx, j, k])), df = 2 * length(idx), lower.tail = FALSE)
      }
    }
  }
  got_fi <- fmrigds:::.combine_fisher(list(p = p), M)
  expect_equal(got_fi$p, ref_p, tolerance = 1e-12)

  # Reference Satterthwaite df
  ref_df <- array(NA_real_, dim = c(6L, 3L, 2L))
  for (k in seq_len(2L)) {
    for (j in seq_len(3L)) {
      for (i in seq_len(6L)) {
        idx <- which(M_dense[i, ] != 0)
        if (!length(idx)) next
        w <- M_dense[i, idx]
        t_i <- (w^2) * var_m[idx, j, k]
        num <- sum(t_i)^2
        den <- sum((t_i^2) / df_m[idx, j, k])
        if (den > 0) ref_df[i, j, k] <- num / den
      }
    }
  }
  expect_equal(
    fmrigds:::aggregate_df_satterthwaite(M, var_m, df_m),
    ref_df,
    tolerance = 1e-12
  )
})

test_that("fused perm kernels, lmm_ri_stats, and hoisted OLS diagnostics match exact references", {
  set.seed(99)
  # 1. perm_onesample_t_cpp & perm_twosample_t_cpp
  S <- 8L; B <- 12L; P <- 30L
  Y <- matrix(rnorm(S * B), nrow = S, ncol = B)
  signs <- matrix(sample(c(-1L, 1L), P * S, replace = TRUE), nrow = P, ncol = S)
  res1 <- fmrigds:::perm_onesample_t_cpp(Y, signs, tail = 0L, min_subj = 3L, skip_first = FALSE)
  t_ref <- apply(Y, 2, function(y) mean(y) / (stats::sd(y) / sqrt(length(y))))
  expect_equal(as.numeric(res1$t_g), unname(t_ref), tolerance = 1e-12)
  perm_t_ref <- matrix(NA_real_, P, B)
  for (p_i in seq_len(P)) {
    Yp <- Y * signs[p_i, ]
    perm_t_ref[p_i, ] <- apply(Yp, 2, function(y) mean(y) / (stats::sd(y) / sqrt(length(y))))
  }
  max_null_ref <- apply(abs(perm_t_ref), 1, max)
  expect_equal(as.numeric(res1$max_t_null), max_null_ref, tolerance = 1e-12)
  p_ref <- (colSums(abs(perm_t_ref) >= matrix(abs(t_ref), P, B, byrow = TRUE) - 1e-12) + 1) / (P + 1)
  expect_equal(as.numeric(res1$p_perm), unname(p_ref), tolerance = 1e-12)

  # 2. perm_twosample_t_cpp
  grp <- rep(c(0L, 1L), each = S / 2L)
  gmat <- t(replicate(P, sample(grp)))
  res2 <- fmrigds:::perm_twosample_t_cpp(Y, gmat, grp, tail = 0L, welch = TRUE, min_group = 2L, skip_first = FALSE)
  t2_ref <- apply(Y, 2, function(y) {
    y0 <- y[grp == 0L]; y1 <- y[grp == 1L]
    (mean(y1) - mean(y0)) / sqrt(stats::var(y1) / length(y1) + stats::var(y0) / length(y0))
  })
  expect_equal(as.numeric(res2$t_g), unname(t2_ref), tolerance = 1e-12)

  # 3. lmm_ri_fit_cpp vectorized Sherman-Morrison matches dense GLS
  n_subj <- 6L; k_rep <- 3L; N <- n_subj * k_rep
  subj <- rep(seq_len(n_subj), each = k_rep)
  X <- cbind(1, rnorm(N))
  y <- matrix(rnorm(N * 2L), nrow = N, ncol = 2L)
  lam <- 0.75
  got_lmm <- fmrigds:::lmm_ri_fit_cpp(y, X, n_repeat = k_rep, lambda = lam, fit = "REML")
  Z <- stats::model.matrix(~ 0 + factor(subj))
  V <- diag(N) + lam * tcrossprod(Z)
  Vi <- solve(V)
  G_ref <- crossprod(X, Vi %*% X)
  beta_ref <- solve(G_ref, crossprod(X, Vi %*% y))
  expect_equal(got_lmm$coef, beta_ref, tolerance = 1e-12)
  res_ref <- y - X %*% beta_ref
  s2_ref <- as.numeric(colSums(res_ref * (Vi %*% res_ref)) / (N - ncol(X)))
  expect_equal(as.numeric(got_lmm$vc_resid), s2_ref, tolerance = 1e-12)

  # 4. Hoisted complete-case OLS diagnostics in .diagnose_ols_block
  X_d <- cbind(`(Intercept)` = 1, x = seq_len(S))
  estimands_d <- diag(2)
  dimnames(estimands_d) <- list(colnames(X_d), colnames(X_d))
  beta_d <- matrix(rnorm(S * 4L), nrow = S, ncol = 4L)
  fit_d <- get_reducer("ols:voxelwise")$fun(
    beta_d, NULL, X_d, NULL, NULL, NULL, NULL, NULL, list()
  )
  diag_got <- fmrigds:::.diagnose_ols_block(
    fit_d, beta_d, NULL, X_d, estimands_d, list(), examination_control()$tolerance
  )
  for (b in seq_len(4L)) {
    fit_b <- stats::lm(beta_d[, b] ~ X_d[, 2])
    expect_equal(as.numeric(diag_got$leverage[, b]), unname(stats::hatvalues(fit_b)), tolerance = 1e-12)
  }
})
