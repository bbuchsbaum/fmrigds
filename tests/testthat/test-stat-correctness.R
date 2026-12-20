test_that("perm:twosample avoids catastrophic cancellation for well-separated groups", {
  set.seed(101)
  y0 <- rnorm(6, mean = 0, sd = 1e-4)
  y1 <- rnorm(6, mean = 1e6, sd = 1e-4)
  beta <- matrix(c(y0, y1), ncol = 1L)
  grp <- c(rep(0L, 6), rep(1L, 6))
  ref <- stats::t.test(y1, y0, var.equal = FALSE)
  res <- fmrigds:::core_perm_twosample_kernel(
    beta,
    opts = list(group = grp, n_perm = 20L, seed = 1L, variance = "welch")
  )
  expect_equal(res$t_g[[1L]], unname(ref$statistic), tolerance = 1e-10)
  expect_equal(res$df[[1L]], unname(ref$parameter), tolerance = 1e-10)

  # Non-finite design column values must be rejected
  X_inf <- cbind(1, c(rep(0, 5), Inf, rep(1, 6)))
  expect_error(
    fmrigds:::core_perm_twosample_kernel(beta, X = X_inf, opts = list(n_perm = 5L)),
    "finite"
  )
})

test_that("fdr:spatial q-values are invariant to unused factor levels and all-NA groups", {
  p <- array(c(0.01, 0.02, 0.4, 0.5), dim = c(4, 1, 1))
  g_base <- new_gds(list(p = p), space_sample_labels(paste0("r", 1:4)), "meta", "c1")
  grp_clean <- factor(c("A", "A", "B", "B"))
  grp_extra <- factor(c("A", "A", "B", "B"), levels = c("A", "B", paste0("U", 1:8)))

  q_clean <- assay(compute(posthoc(g_base, "fdr:spatial", options = list(group = grp_clean))), "q")
  q_extra <- assay(compute(posthoc(g_base, "fdr:spatial", options = list(group = grp_extra))), "q")
  expect_equal(q_extra, q_clean, tolerance = 1e-15)

  # Adding a large all-NA group must not inflate q-values of tested groups
  p_na <- array(c(0.01, 0.02, 0.4, 0.5, rep(NA_real_, 16)), dim = c(20, 1, 1))
  g_na <- new_gds(list(p = p_na), space_sample_labels(paste0("r", 1:20)), "meta", "c1")
  grp_na <- factor(c("A", "A", "B", "B", rep("C_empty", 16)))
  q_na <- assay(compute(posthoc(g_na, "fdr:spatial", options = list(group = grp_na))), "q")
  expect_equal(q_na[1:4, 1, 1], q_clean[, 1, 1], tolerance = 1e-15)
  expect_true(all(is.na(q_na[5:20, 1, 1])))
})

test_that("posthoc fdr:bh with explicit options$source works on nonspatial perm:onesample", {
  set.seed(7)
  beta <- array(rnorm(30, mean = 0.8), dim = c(5, 6, 1))
  g <- as_gds(
    list(beta = beta, var = array(1, dim(beta))),
    subjects = paste0("s", 1:6),
    contrasts = "c1"
  )
  out <- g |>
    reduce(method = "perm:onesample", options = list(n_perm = 20L, seed = 1L)) |>
    posthoc("fdr:bh", options = list(source = "p_perm")) |>
    compute()
  expect_equal(
    as.numeric(assay(out, "q")[, 1, 1]),
    stats::p.adjust(as.numeric(assay(out, "p_perm")[, 1, 1]), method = "BH"),
    tolerance = 1e-15
  )
})

test_that("LMM handles saturation (df_res == 0), paired df = N - 1, and n_repeat < 2", {
  # Saturated design (4 obs, 4 params) -> NA outputs, no fabricated SE / NaN warning
  X_sat <- diag(4)
  Y_sat <- matrix(rnorm(8), nrow = 4, ncol = 2)
  expect_equal(fmrigds:::lmm_ri_objective_cpp(Y_sat, X_sat, n_repeat = 2L, lambda = 0.5), Inf)
  expect_error(fmrigds:::lmm_ri_fit_cpp(Y_sat, X_sat, n_repeat = 2L, lambda = 0.5), "singular or invalid")

  # Paired K = 2 design matches paired t-test df = N - 1 and p-value
  set.seed(12)
  N <- 6
  u <- rnorm(N, sd = 1)
  y1 <- u + rnorm(N, sd = 0.2)
  y2 <- u + 0.5 + rnorm(N, sd = 0.2)
  beta <- array(NA_real_, dim = c(1, N, 2))
  beta[1, , 1] <- y1
  beta[1, , 2] <- y2
  g <- new_gds(
    list(beta = beta, var = array(0.05, dim(beta))),
    space_sample_labels("v1"),
    subjects = paste0("s", 1:N),
    contrasts = c("c0", "c1")
  )
  g <- with_contrast_data(g, data.frame(cond = c(0, 1), row.names = c("c0", "c1")))
  out <- compute(reduce(g, method = "lmm:ri", formula = ~ cond))
  tt <- stats::t.test(y2, y1, paired = TRUE)
  expect_equal(as.numeric(assay(out, "df_coef:cond")), N - 1)
  expect_equal(as.numeric(assay(out, "t_coef:cond")), unname(tt$statistic), tolerance = 1e-4)
  expect_equal(as.numeric(assay(out, "p_coef:cond")), tt$p.value, tolerance = 1e-4)

  # n_repeat == 1 rejected explicitly
  g1 <- new_gds(
    list(beta = beta[, , 1, drop = FALSE], var = array(0.05, c(1, N, 1))),
    space_sample_labels("v1"),
    subjects = paste0("s", 1:N),
    contrasts = "c0"
  )
  expect_error(compute(reduce(g1, method = "lmm:ri", formula = ~ 1)), "at least 2 repeated contrasts")
  expect_error(compute(reduce(g1, method = "lmm:ri_knownvar", formula = ~ 1)), "at least 2 repeated contrasts")

  # lmm_knownvar start helper handles length-1 vector without NA crash
  st <- fmrigds:::.lmm_knownvar_start(1.5, 0.2, matrix(1, 1, 1), "ri", "diag")
  expect_true(all(is.finite(st)))
})

test_that("meta k = 1 avoids 1-ULP tau2/I2 amplification and combiners enforce validity", {
  y <- matrix(1e8 + 0.1, nrow = 1, ncol = 1)
  v <- matrix(3e-7, nrow = 1, ncol = 1)
  fe <- fmrigds:::meta_fe_cpp(y, v, min_subj = 1L)
  re <- fmrigds:::meta_re_dl_cpp(y, v, min_subj = 1L)
  fe_r <- fmrigds:::.colwise_fe(y, v, min_subj = 1L)
  t2_r <- fmrigds:::.colwise_tau2_dl(y, v)
  expect_equal(fe$Q, 0)
  expect_equal(fe$I2, 0)
  expect_equal(re$tau2, 0)
  expect_equal(re$I2, 0)
  expect_equal(fe_r$I2, 0)
  expect_equal(t2_r, 0)

  # Stouffer zero-weight subject does not count toward min_subj
  z <- matrix(c(2.0, 3.0), nrow = 2, ncol = 1)
  st_cpp <- fmrigds:::stouffer_combine_cpp(z, weights = c(0, 1), min_subj = 2L)
  st_r <- fmrigds:::.stouffer_fallback(z, weights = c(0, 1), min_subj = 2L)
  expect_true(is.na(st_cpp$z_g))
  expect_true(is.na(st_r$z_g))
  expect_error(fmrigds:::stouffer_combine_cpp(z, weights = c(1, 1, 1)), "weights length")

  # Fisher k = 0 returns NA even when min_subj = 0; Lancaster rejects NA_integer_
  f0 <- fmrigds:::fisher_combine_cpp(matrix(NA_real_, 2, 1), min_subj = 0L)
  expect_true(is.na(f0$chi2))
  expect_error(
    fmrigds:::lancaster_combine_cpp(matrix(c(0.1, 0.2), 2, 1), dfw = c(NA_integer_, 2L)),
    "positive integers"
  )
})

test_that("ols:voxelwise QR handles ill-conditioned predictors accurately", {
  x <- 100001:100006
  y <- c(1.2, 2.5, 4.1, 5.0, 6.8, 8.2)
  X <- cbind(`(Intercept)` = 1, x = x)
  res <- fmrigds:::ols_voxelwise_cpp(matrix(y, ncol = 1L), X, return_cov_tri = TRUE)
  fit <- stats::lm(y ~ x)
  expect_equal(unname(res$coef[, 1]), unname(stats::coef(fit)), tolerance = 1e-8)
  expect_equal(unname(res$se_coef[, 1]), unname(summary(fit)$coefficients[, 2]), tolerance = 1e-8)
})

test_that("derive_p, derive_z, Satterthwaite df, variance propagation, and coef_contrast edge cases", {
  # 2D [subject x contrast] df broadcast
  t_arr <- array(seq(1, 3, length.out = 12), dim = c(3, 2, 2))
  df_2d <- matrix(c(10, 20, 30, 40), nrow = 2, ncol = 2)
  p_got <- fmrigds:::derive_p(list(t = t_arr, df = df_2d))
  for (i in 1:3) for (j in 1:2) for (k in 1:2) {
    expect_equal(p_got[i, j, k], 2 * stats::pt(-abs(t_arr[i, j, k]), df_2d[j, k]), tolerance = 1e-14)
  }

  # Large F stays finite on log scale
  z_f <- fmrigds:::derive_z(list(
    F = array(1e4, c(1, 1, 1)),
    df1 = array(1, c(1, 1, 1)),
    df2 = array(100, c(1, 1, 1)),
    beta = array(1, c(1, 1, 1))
  ))
  expect_true(is.finite(z_f[1, 1, 1]) && z_f[1, 1, 1] > 10)

  # Satterthwaite with all-zero variances returns NA, not Inf
  df_zero <- fmrigds:::aggregate_df_satterthwaite(
    matrix(c(0.5, 0.5), nrow = 1),
    array(c(0, 0), c(2, 1, 1)),
    array(c(10, 10), c(2, 1, 1))
  )
  expect_true(is.na(df_zero[1, 1, 1]))

  # Empty target row returns NA in both independent and covariance variance propagation
  M_empty <- rbind(c(0.5, 0.5), c(0, 0))
  b <- array(c(1, 2), c(2, 1, 1))
  v <- array(c(0.2, 0.3), c(2, 1, 1))
  p_ind <- fmrigds:::propagate_variance_independent(M_empty, b, v)
  p_cov <- fmrigds:::propagate_variance_covariance(M_empty, b, v, function(idx) diag(length(idx)))
  expect_true(is.na(p_ind$beta[2, 1, 1]) && is.na(p_ind$var[2, 1, 1]))
  expect_true(is.na(p_cov$beta[2, 1, 1]) && is.na(p_cov$var[2, 1, 1]))

  # coef_contrast joint rejects linearly dependent rows
  set.seed(2)
  N <- 10
  subj <- paste0("s", 1:N)
  beta <- array(rnorm(2 * N), c(2, N, 1), dimnames = list(c("v1", "v2"), subj, "c1"))
  g <- with_col_data(
    as_gds(list(beta = beta, var = array(1, dim(beta)))),
    data.frame(a = rnorm(N), b = rnorm(N), row.names = subj)
  )
  fit <- compute(reduce(g, method = "ols:voxelwise", formula = ~ a + b, options = list(return_cov = "tri")))
  C_dep <- rbind(c(a = 1, b = -1), c(a = 2, b = -2))
  expect_error(coef_contrast(fit, C_dep, joint = TRUE), "linearly independent")
})
