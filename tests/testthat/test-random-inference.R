.random_inference_gds <- function(beta, var) {
  new_gds(
    assays = list(
      beta = array(beta, dim = c(nrow(beta), ncol(beta), 1L)),
      var = array(var, dim = c(nrow(var), ncol(var), 1L))
    ),
    space = space_sample_labels(paste0("v", seq_len(nrow(beta)))),
    subjects = paste0("s", seq_len(ncol(beta))),
    contrasts = "task"
  )
}

.expect_random_reference <- function(fit, reference, sample, hk = FALSE) {
  expect_equal(assay(fit, "beta_g")[sample, 1, 1], as.numeric(reference$beta), tolerance = 2e-7)
  expect_equal(assay(fit, "tau2")[sample, 1, 1], reference$tau2, tolerance = 2e-7)
  expect_equal(assay(fit, "se_g")[sample, 1, 1], reference$se, tolerance = 2e-7)
  expect_equal(assay(fit, "p_g")[sample, 1, 1], reference$pval, tolerance = 2e-7)
  if (hk) {
    expect_equal(assay(fit, "t_g")[sample, 1, 1], reference$zval, tolerance = 2e-7)
    expect_equal(assay(fit, "df")[sample, 1, 1], reference$k - 1)
  }
}

test_that("summary random effects match metafor across estimator and inference choices", {
  skip_if_not_installed("metafor")
  beta <- rbind(
    c(-1, 0.3, 1.1, 2.8, 1.4, 0.2),
    c(0.10, 0.16, 0.13, 0.11, NA, 0.14)
  )
  var <- rbind(
    c(0.1, 0.5, 0.2, 0.8, 0.3, 0.1),
    c(0.20, 0.22, 0.19, 0.21, NA, 0.20)
  )
  g <- .random_inference_gds(beta, var)

  # DL/Wald is the compatibility default and remains on the compiled path.
  dl_wald <- suppressWarnings(compute(reduce(g, method = "random")))
  expect_false(any(c("t_g", "df") %in% names(assays(dl_wald))))
  for (sample in 1:2) {
    keep <- is.finite(beta[sample, ]) & is.finite(var[sample, ])
    reference <- metafor::rma.uni(beta[sample, keep], var[sample, keep], method = "DL", test = "z")
    .expect_random_reference(dl_wald, reference, sample)
  }

  # Estimation and the small-sample inference choice are independent.
  for (tau2 in c("DL", "REML")) {
    for (inference in c("wald", "HK", "modified_HK")) {
      fit <- suppressWarnings(compute(reduce(g, method = "meta:re", options = list(tau2 = tau2, inference = inference))))
      test <- if (identical(inference, "wald")) "z" else if (identical(inference, "HK")) "knha" else "adhoc"
      for (sample in 1:2) {
        keep <- is.finite(beta[sample, ]) & is.finite(var[sample, ])
        reference <- metafor::rma.uni(
          beta[sample, keep], var[sample, keep], method = tau2, test = test,
          control = list(threshold = 1e-10, maxiter = 1000)
        )
        .expect_random_reference(fit, reference, sample, hk = !identical(inference, "wald"))
      }
    }
  }
})

test_that("REML random-effects estimation permits a zero-heterogeneity boundary", {
  skip_if_not_installed("metafor")
  beta <- matrix(c(1, 1, 1, 1), nrow = 1)
  var <- matrix(c(0.1, 0.2, 0.3, 0.4), nrow = 1)
  fit <- compute(reduce(.random_inference_gds(beta, var), method = "random", options = list(tau2 = "REML")))
  reference <- metafor::rma.uni(drop(beta), drop(var), method = "REML", test = "z")
  .expect_random_reference(fit, reference, 1)
  expect_equal(assay(fit, "tau2")[1, 1, 1], 0, tolerance = 1e-12)
})

test_that("REML is scale-equivariant and ignores a huge-variance outlier when bracketing", {
  skip_if_not_installed("metafor")
  beta <- c(-1, 0.3, 1.1, 2.8, 1.4, 0.2)
  var <- c(0.1, 0.5, 0.2, 0.8, 0.3, 0.1)
  fit <- fmrigds:::core_meta_re_dl_kernel(matrix(beta, ncol = 1L), matrix(var, ncol = 1L),
    opts = list(tau2 = "REML", inference = "HK")
  )
  scaled <- fmrigds:::core_meta_re_dl_kernel(matrix(beta * 1e-3, ncol = 1L), matrix(var * 1e-6, ncol = 1L),
    opts = list(tau2 = "REML", inference = "HK")
  )
  expected_tau2 <- fit$tau2 * 1e-6
  expect_lt(abs(scaled$tau2 - expected_tau2), 1e-8 * max(abs(expected_tau2), 1e-15))
  expect_equal(scaled$beta_g, fit$beta_g * 1e-3, tolerance = 1e-8)
  expect_equal(scaled$se_g, fit$se_g * 1e-3, tolerance = 1e-8)
  expect_equal(scaled$p_g, fit$p_g, tolerance = 1e-8)

  y <- c(0.001, -0.001, 0.002, 10)
  v <- c(1e-6, 2e-6, 1e-6, 1e12)
  observed <- fmrigds:::core_meta_re_dl_kernel(matrix(y, ncol = 1L), matrix(v, ncol = 1L),
    opts = list(tau2 = "REML")
  )
  reference <- suppressWarnings(metafor::rma.uni(
    y, v, method = "REML", test = "z",
    control = list(threshold = 1e-14, maxiter = 1000)
  ))
  expect_lt(abs(observed$tau2 - reference$tau2), 1e-7 * max(abs(reference$tau2), 1e-12))
})

test_that("HK requires residual degrees of freedom and handles an exact zero scale", {
  one <- fmrigds:::core_meta_re_dl_kernel(matrix(1, ncol = 1L), matrix(0.1, ncol = 1L),
    opts = list(tau2 = "REML", min_subjects = 1L)
  )
  expect_true(is.na(one$beta_g))

  zero <- fmrigds:::core_meta_re_dl_kernel(matrix(c(0, 0), ncol = 1L), matrix(c(0.1, 0.2), ncol = 1L),
    opts = list(tau2 = "REML", inference = "HK", min_subjects = 1L)
  )
  expect_true(is.na(zero$t_g))
  expect_true(is.na(zero$p_g))
  expect_false(is.nan(zero$p_g))

  nonzero <- fmrigds:::core_meta_re_dl_kernel(matrix(c(1, 1), ncol = 1L), matrix(c(0.1, 0.2), ncol = 1L),
    opts = list(tau2 = "REML", inference = "HK")
  )
  expect_identical(nonzero$t_g, Inf)
  expect_identical(nonzero$z_g, Inf)
  expect_equal(nonzero$p_g, 0)

  modified <- fmrigds:::core_meta_re_dl_kernel(matrix(c(0, 0), ncol = 1L), matrix(c(0.1, 0.2), ncol = 1L),
    opts = list(tau2 = "REML", inference = "modified_HK")
  )
  expect_equal(modified$t_g, 0)
  expect_equal(modified$p_g, 1)
})

test_that("REML has the equal-variance closed form, including small groups", {
  for (y in list(c(-1, 0, 2, 3), c(0, 2))) {
    v <- rep(0.5, length(y))
    observed <- fmrigds:::core_meta_re_dl_kernel(matrix(y, ncol = 1L), matrix(v, ncol = 1L),
      opts = list(tau2 = "REML")
    )
    expect_equal(observed$tau2, max(0, stats::var(y) - 0.5), tolerance = 1e-7)
  }
})

test_that("REML compares separated likelihood peaks on unequal variance scales", {
  y <- c(-.65214, -27.138, -117.874, 1.99688, .04199, .99673)
  v <- c(.16899, 232.0824, 386.3691, 5.05162, .006729, .033485)
  # Independent restricted likelihood using adjacent differences.
  D <- diff(diag(length(y)))
  u <- D %*% y
  ll <- function(tau) {
    V <- D %*% diag(v + tau) %*% t(D)
    -.5 * (as.numeric(determinant(V, logarithm = TRUE)$modulus) + drop(crossprod(u, solve(V, u))))
  }
  lower <- stats::optimize(ll, c(0, 1), maximum = TRUE)
  upper <- stats::optimize(ll, c(100, 10000), maximum = TRUE)
  expect_gt(upper$objective, lower$objective + 5)
  fit <- compute(reduce(.random_inference_gds(rbind(y), rbind(v)), "random",
                        options = list(tau2 = "REML")))
  expect_equal(assay(fit, "tau2")[1], upper$maximum, tolerance = 1e-6)
  expect_equal(assay(fit, "beta_g")[1], stats::weighted.mean(y, 1 / (v + upper$maximum)), tolerance = 1e-6)
})
