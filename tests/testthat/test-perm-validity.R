test_that("permutation reducers validate supplied resampling matrices before coercion", {
  beta <- matrix(c(1, 2, 4, 8, 2, 3, 5, 9), ncol = 2)
  expect_error(
    fmrigds:::core_perm_onesample_kernel(beta, opts = list(signs = matrix(c(1, 0, -1, 1), 1))),
    "entries -1/1"
  )
  expect_error(
    fmrigds:::core_perm_twosample_kernel(beta, opts = list(
      group = c(0, 0, 1, 1), group_mat = matrix(c(0, 0, 2, 1), 1)
    )),
    "entries 0/1"
  )
})

test_that("missing and degenerate sign flips use defined marginal draws", {
  beta <- matrix(c(1, 2, 4, 8, 2, NA, 5, 9), ncol = 2)
  signs <- rbind(c(1L, 1L, 1L, 1L), c(-1L, 1L, -1L, 1L))
  got <- fmrigds:::core_perm_onesample_kernel(beta, opts = list(signs = signs))
  expect_true(all(is.finite(got$p_perm)))

  beta[2, 2] <- NaN
  expect_equal(core_perm_onesample_kernel(beta, opts = list(signs = signs))$p_perm, got$p_perm)
  beta[2, 2] <- Inf
  expect_error(core_perm_onesample_kernel(beta, opts = list(signs = signs)), "finite")
  flips <- as.matrix(expand.grid(rep(list(c(1, -1)), 4)))
  equal_mag <- matrix(c(1, 1, 1, -1), ncol = 1)
  result <- core_perm_onesample_kernel(equal_mag, opts = list(signs = flips))
  # Two constant assignments, eight as extreme as the observed one.
  expect_equal(result$p_perm, 8 / 14)
  expect_equal(result$p_fwer, 8 / 14)
  shifted <- matrix(1e6 + c(0, .001, .002, .004), ncol = 1)
  result <- core_perm_onesample_kernel(shifted, opts = list(signs = flips))
  expect_equal(result$t_g, unname(t.test(shifted)$statistic), tolerance = 1e-9)
})

test_that("permutation t statistics are stable under a common large offset", {
  group <- rep(0:1, each = 3)
  y <- c(1000000001, 1000000002, 1000000004, 1000000005, 1000000007, 1000000008)
  res <- fmrigds:::core_perm_twosample_kernel(
    matrix(y, ncol = 1), opts = list(group = group, n_perm = 19L, seed = 1L)
  )
  y <- y - 1e9
  ref <- fmrigds:::core_perm_twosample_kernel(
    matrix(y, ncol = 1), opts = list(group = group, n_perm = 19L, seed = 1L)
  )
  expect_equal(res$p_perm, ref$p_perm)
  expect_equal(res$p_fwer, ref$p_fwer)
  expect_equal(res$t_g, unname(stats::t.test(y[group == 1], y[group == 0])$statistic), tolerance = 1e-10)
})

test_that("relabelling cannot silently count draws with insufficient finite support", {
  group <- rep(0:1, each = 3)
  assignments <- t(combn(6, 3, function(i) as.integer(1:6 %in% i)))
  beta <- matrix(c(1, 2, NA, 4, 5, NA), ncol = 1)
  ref <- core_perm_twosample_kernel(beta, opts = list(
    group = group, group_mat = assignments[20:1, ]
  ))
  expect_equal(ref$p_perm, 4 / 12)
  expect_equal(ref$p_fwer, 4 / 12)
  expect_error(core_perm_twosample_kernel(beta, opts = list(
    group = group, group_mat = matrix(c(0, 0, 1, 1, 1, 1), 1)
  )), "preserve the observed group sizes")
})

test_that("spatial inference handles a constant null map on an eligible voxel", {
  y <- array(rep(c(1, 1, 1, -1), each = 8), c(8, 4, 1))
  g <- new_gds(list(beta = y, var = y^2), space_voxel(rep(2L, 3), diag(4)),
               paste0("s", 1:4), "c1")
  signs <- rbind(rep(1L, 4), c(1L, 1L, 1L, -1L))
  res <- compute(reduce(g, "perm:onesample", options = list(
    signs = signs, spatial = c("cluster", "tfce")
  )))
  expect_equal(c(assay(res, "p_perm")), rep(1,8))
  expect_equal(c(assay(res, "p_fwer")), rep(1,8))
})

test_that("partial coverage does not cause seed-dependent failures", {
  set.seed(4)
  beta <- matrix(rnorm(30 * 50), 30)
  beta[-c(1:4, 16:19), 1] <- NaN
  for (seed in 1:20) {
    result <- core_perm_twosample_kernel(beta, opts = list(
      group = rep(0:1, each = 15), n_perm = 20L, seed = seed
    ))
    expect_true(all(is.finite(result$p_perm) & result$p_fwer >= result$p_perm))
  }
})

test_that("max-T considers features unestimable under the observed assignment", {
  groups <- t(combn(6, 3, function(i) as.integer(1:6 %in% i)))[20:1, ]
  y <- cbind(c(1, 2, NA, 4, 5, NA), c(1, 1.1, 9, 10, NA, NA), c(1, 4, 8, 6, 8, 11))
  stat <- apply(groups, 1, function(g) apply(y, 2, function(x) {
    a <- x[g == 1 & is.finite(x)]
    b <- x[g == 0 & is.finite(x)]
    if (min(length(a), length(b)) < 2) return(NA_real_)
    abs(unname(t.test(a, b)$statistic))
  }))
  maxima <- apply(stat, 2, max, na.rm = TRUE)
  for (i in seq_len(nrow(groups))) {
    ordering <- c(i, setdiff(seq_len(nrow(groups)), i))
    out <- core_perm_twosample_kernel(y, opts = list(
      group = groups[i, ], group_mat = groups[ordering, ]
    ))
    raw <- rowMeans(stat >= stat[, i] - 1e-10, na.rm = TRUE)
    raw[is.nan(raw)] <- NA_real_
    adj <- vapply(stat[, i], function(t) mean(maxima >= t - 1e-10), numeric(1))
    expect_equal(out$p_perm, raw)
    expect_equal(out$p_fwer, pmax(raw, adj))
  }
})
