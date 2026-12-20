test_that("perm_onesample_spatial_cpp guards TFCE overflow, dims, and voxels cleanly", {
  # Extreme t-statistic (~1e12) must error cleanly instead of overflowing int / OOM
  beta_huge <- matrix(1 + c(-1, 1, -1, 1, -1, 1) * 1e-12, nrow = 6, ncol = 2)
  signs <- rbind(
    rep(1L, 6),
    c(1L, -1L, 1L, -1L, 1L, -1L),
    c(-1L, 1L, -1L, 1L, -1L, 1L)
  )
  expect_error(
    fmrigds:::perm_onesample_spatial_cpp(
      beta = beta_huge,
      sign_mat = signs,
      dims = c(2L, 1L, 1L),
      voxels = c(1L, 2L),
      connectivity = 6L,
      tail = 0L,
      min_subj = 2L,
      skip_first = TRUE,
      do_tfce = TRUE,
      do_cluster = FALSE,
      H = 2.0,
      E = 0.5,
      dh = 0.1,
      cluster_threshold = 2.0,
      stat_type = 0L,
      threads = 1L
    ),
    "TFCE height grid exceeds maximum"
  )

  # NA_integer_ or non-positive voxels / dims must error cleanly
  beta_ok <- matrix(rnorm(12), nrow = 6, ncol = 2)
  expect_error(
    fmrigds:::perm_onesample_spatial_cpp(
      beta_ok, signs, c(2L, 1L, 1L), c(NA_integer_, 2L),
      6L, 0L, 2L, TRUE, TRUE, FALSE, 2.0, 0.5, 0.1, 2.0, 1L, 1L
    ),
    "positive integers"
  )
  expect_error(
    fmrigds:::perm_onesample_spatial_cpp(
      beta_ok, signs, c(2L, 1L, 1L), c(0L, 2L),
      6L, 0L, 2L, TRUE, TRUE, FALSE, 2.0, 0.5, 0.1, 2.0, 1L, 1L
    ),
    "positive integers"
  )
  expect_error(
    fmrigds:::perm_onesample_spatial_cpp(
      beta_ok, signs, c(2L, 0L, 1L), c(1L, 2L),
      6L, 0L, 2L, TRUE, TRUE, FALSE, 2.0, 0.5, 0.1, 2.0, 1L, 1L
    ),
    "dims entries must be positive"
  )
})

test_that("meta C++ kernels validate dimensions and handle extreme/singular G safely", {
  beta <- matrix(1:12, nrow = 4, ncol = 3)
  var_bad <- matrix(1, nrow = 4, ncol = 2)
  var_ok <- matrix(1, nrow = 4, ncol = 3)
  X_ok <- cbind(1, c(0, 0, 1, 1))
  X_bad <- cbind(1, c(0, 1, 1))

  expect_error(fmrigds:::meta_fe_cpp(beta, var_bad), "identical dimensions")
  expect_error(fmrigds:::meta_re_dl_cpp(beta, var_bad), "identical dimensions")
  expect_error(fmrigds:::meta_fe_reg_cpp(beta, var_bad, X_ok), "identical dimensions")
  expect_error(fmrigds:::meta_fe_reg_cpp(beta, var_ok, X_bad), "one row per subject")
  expect_error(fmrigds:::meta_re_reg_dl_cpp(beta, var_bad, X_ok), "identical dimensions")
  expect_error(fmrigds:::meta_re_reg_dl_cpp(beta, var_ok, X_bad), "one row per subject")

  # Extreme overflowing design matrix in meta_re_reg_dl_cpp must not crash
  X_huge <- cbind(1, c(0, 0, 1e200, 1e200))
  res_huge <- fmrigds:::meta_re_reg_dl_cpp(beta, var_ok, X_huge)
  expect_true(all(is.na(res_huge$coef)))
})

test_that("SABHA handles NA neighbors, min_pi0 = 0, and extreme weight ratios safely", {
  # NA neighbor must not alias to group 1
  pi0 <- c(0.1, 0.9, 0.9)
  nb <- list(integer(0), NA_integer_, integer(0))
  sm <- fmrigds:::sabha_pi0_smooth_cpp(pi0, nb, lambda = 1.0, iters = 1L)
  expect_equal(sm, c(0.1, 0.9, 0.9), tolerance = 1e-12)

  # min_pi0 = 0 with pi0_raw == 0 must prioritize, not suppress, the signal group
  p <- c(rep(1e-5, 20), rep(0.8, 80))
  grp <- c(rep(1L, 20), rep(2L, 80))
  res <- spatial_fdr_sabha(p = p, group = grp, lambda = 0, min_pi0 = 0, alpha = 0.05)
  expect_equal(res$k, 20)
  expect_true(all(res$reject[1:20]))
  expect_true(all(!res$reject[21:100]))
  expect_true(all(is.finite(res$q)))
  expect_true(all(res$q[1:20] <= 0.05))

  # Extreme finite weight ratios: zero-underflowed valid tests get q = 1, not NA
  wb <- fmrigds:::sabha_weighted_bh_cpp(
    p = c(1e-5, 0.5, 0.5),
    w = c(1e308, 1, 1e-308),
    alpha = 0.05
  )
  scaled <- ifelse(wb$w_norm > 0, c(1e-5, 0.5, 0.5) / wb$w_norm, Inf)
  qv <- fmrigds:::sabha_bh_qvalues_scaled_cpp(scaled)
  expect_equal(qv, c(1e-5, 1, 1), tolerance = 1e-12)
  expect_identical(sum(wb$reject), as.integer(wb$k))
})

test_that("options(fmrigds.threads) updates package thread count cleanly", {
  old <- options(fmrigds.threads = 1L)
  on.exit(options(old), add = TRUE)
  expect_identical(fmrigds:::.set_threads_from_option(), 1L)
  beta <- matrix(rnorm(24), nrow = 6, ncol = 4)
  var <- matrix(1, nrow = 6, ncol = 4)
  out <- fmrigds:::core_meta_fe_kernel(beta, var)
  expect_length(out$beta_g, 4L)
  expect_true(all(is.finite(out$beta_g)))
})
