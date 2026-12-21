.release_gds <- function() {
  id <- paste0("s", 1:6)
  beta <- array(seq_len(24), c(2, 6, 2))
  g <- new_gds(
    list(beta = beta, var = array(1, dim(beta))),
    space_sample_labels(c("left", "right")), id, c("a", "b"),
    col_data = data.frame(
      age = 1:6,
      group = factor(rep(c("treated", "control"), each = 3),
                     levels = c("treated", "control")),
      row.names = id
    ),
    row_data = data.frame(score = c(42, 75))
  )
  with_contrast_data(g, data.frame(task = c("a", "b"), row.names = c("a", "b")))
}

test_that("blocks keep subject and contrast identities through model fitting", {
  g <- .release_gds()
  path <- tempfile(fileext = ".h5")
  invisible(compute(g, sink = "h5", path = path))
  for (p in list(as_plan(g), gds(path), gds(gds_to_tibble(g), format = "tabular",
                                          col_data = col_data(g), contrast_data = contrast_data(g)))) {
    for (j in list(6:1, c(4, 1, 6, 2))) {
      block <- list(subject = j, contrast = 2:1)
      z <- compute(p, block = block)
      expect_identical(subjects(z), subjects(g)[j])
      expect_identical(contrasts(z), c("b", "a"))
      expect_equal(col_data(z)$age, j)
      expect_equal(contrast_data(z)$task, c("b", "a"))
      expect_equal(unname(assay(z, "beta")), assay(g, "beta")[, j, 2:1])
      fit <- compute(reduce(p, method = "ols:voxelwise", formula = ~ age), block = block)
      expect_equal(c(assay(fit, "coef:age")), rep(2, 4))
    }
  }
})

test_that("an existing plan cannot silently relabel a reordered file", {
  f <- tempfile(fileext = ".csv")
  tab <- gds_to_tibble(.release_gds())
  utils::write.csv(tab, f, row.names = FALSE)
  p <- gds(f)
  utils::write.csv(tab[order(tab$subject, decreasing = TRUE), ], f, row.names = FALSE)
  expect_error(compute(p), "axis changed")
})

test_that("HDF5 preserves treatment direction, factor details and variance provenance", {
  g <- .release_gds()
  cd <- col_data(g)
  cd$ord <- ordered(c(1:5, NA), levels = 6:1)
  cd$coded <- factor(letters[1:6])
  attr(cd$coded, "contrasts") <- stats::contr.sum(letters[1:6])
  g <- with_col_data(g, cd)
  roundtrip <- function(x) {
    f <- tempfile(fileext = ".h5")
    invisible(compute(x, sink = "h5", path = f))
    gds(f)
  }
  p <- roundtrip(g)
  expect_equal(col_data(p), cd)
  expect_equal(row_data(p)$score, c(42, 75))
  fit <- function(x) compute(reduce(x, method = "ttest:welch", formula = ~ group))
  expect_equal(assay(fit(p), "beta_g"), assay(fit(g), "beta_g"))
  expect_true(all(assay(fit(p), "beta_g") > 0))
  expect_s3_class(compute(reduce(p, method = "fixed")), "gds")
  g$metadata$synthetic_var <- TRUE
  p <- roundtrip(g)
  expect_error(reduce(p, method = "fixed"), "synthetic")
  expect_error(reduce(compute(subset(p, subject = 1:3)), method = "random"), "synthetic")

  # Older files carry the flag only in metadata JSON.
  f <- tempfile(fileext = ".h5")
  invisible(compute(g, sink = "h5", path = f))
  h5 <- hdf5r::H5File$new(f, mode = "r+")
  tryCatch(h5$link_delete("/gds/metadata/synthetic_var"), finally = h5$close_all())
  expect_error(reduce(gds(f), method = "fixed"), "synthetic")
})

test_that("preview cannot truncate an existing export or create a new one", {
  f <- tempfile(fileext = ".csv")
  h <- tempfile(fileext = ".h5")
  plan <- write_out(.release_gds(), f, "csv")
  invisible(compute(plan))
  original <- readLines(f)
  out <- preview(write_out(plan, h, "h5"), n = 1)
  expect_equal(dim(assay(out, "beta"))[1], 1L)
  expect_identical(readLines(f), original)
  expect_false(file.exists(h))
})

test_that("masking requires a common grid and aligns metadata at absent voxels", {
  make <- function(i, shift = 0) {
    a <- diag(4)
    a[1, 4] <- shift
    new_gds(list(z = array(i, c(2, 1, 1))),
            space_voxel(c(3, 2, 1), a, mask_idx = i, storage = "packed"),
            "s", "c", row_data = data.frame(id = i))
  }
  x <- make(1:2)
  y <- make(2:3)
  expect_error(common_mask(x, make(1:2, 100)), "affine")
  expect_equal(row_data(apply_common_mask(x, y)$g1)$id, 2)
  u <- apply_common_mask(x, y, "union")
  expect_identical(u$g1$space$mask_idx, 1:3)
  expect_identical(u$g2$space$mask_idx, 1:3)
  expect_equal(c(assay(u$g1, "z")), c(1, 2, NA))
  expect_equal(row_data(u$g2)$id, c(NA, 2, 3))
})

test_that("NIfTI masks with equal dimensions and different origins are rejected", {
  skip_if_not_installed("neuroim2")
  f <- tempfile(fileext = ".nii")
  m <- tempfile(fileext = ".nii")
  write_image <- function(path, shift) {
    a <- diag(4)
    a[1, 4] <- shift
    sp <- neuroim2::NeuroSpace(dim = c(2L, 2L, 2L), trans = a)
    neuroim2::write_vol(neuroim2::NeuroVol(array(1:8, c(2, 2, 2)), sp), path)
  }
  write_image(f, 0)
  write_image(m, 100)
  expect_error(gds(list(beta = f), format = "nifti", mask = m), "affine")
  expect_error(space_from_nifti(f, m), "affine")
  expect_error(as_gds(neuroim2::read_vol(f), mask = neuroim2::read_vol(m)), "affine")
  expect_s3_class(space_from_nifti(f, f), "space_voxel")
})

test_that("Fisher rejects impossible probabilities but accepts missing values", {
  g <- new_gds(list(p = array(c(NA, .5), c(1, 2, 1))), space_sample_labels("x"), c("a", "b"), "c")
  expect_equal(assay(compute(reduce(g, "fisher")), "p_g")[1], .5)
  for (endpoint in c(0, 1)) {
    g$assays$p[] <- endpoint
    expect_equal(assay(compute(reduce(g, "fisher")), "p_g")[1], endpoint)
  }
  for (bad in c(-1, 1.01, Inf)) {
    g$assays$p[1] <- bad
    expect_error(compute(reduce(g, "fisher")), "p-values")
    expect_error(compute(map_to(g, g$space, diag(1), combine = "fisher")), "p-values")
  }
})

test_that("late subject blocks also align positional designs and group labels", {
  g <- .release_gds()
  X <- cbind(intercept = 1, age = 1:6)
  p <- reduce(g, "ols:voxelwise", options = list(X = X))
  expect_equal(c(assay(compute(p, block = list(subject = 6:1)), "coef:age")), rep(2, 4))
  p <- reduce(g, "ttest:welch", options = list(group = rep(0:1, each = 3)))
  expect_equal(assay(compute(p, block = list(subject = 6:1)), "beta_g"), assay(compute(p), "beta_g"))
})

test_that("the plan digest distinguishes different covariate assignments", {
  g <- .release_gds()
  p <- as_plan(g)
  q <- p
  q$meta$col_data$age <- rev(q$meta$col_data$age)
  expect_false(identical(fmrigds:::digest_plan(p), fmrigds:::digest_plan(q)))
})
