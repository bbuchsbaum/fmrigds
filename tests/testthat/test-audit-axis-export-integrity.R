test_that("export refuses col_data names that overwrite axes or assays", {
  g <- new_gds(
    list(beta = array(1:2, c(1, 2, 1)), var = array(1, c(1, 2, 1))),
    space_sample_labels("roi"), c("s1", "s2"), "c",
    col_data = data.frame(beta = c(101, 102), row.names = c("s1", "s2"))
  )
  expect_error(gds_to_tibble(g, include_col_data = TRUE), "collide")
  expect_error(.write_gds_csv(g, tempfile(fileext = ".csv"),
                               list(include_col_data = TRUE)), "collide")
})

test_that("linear maps honour their declared source and target axis order", {
  source <- space_sample_labels(c("A", "B"))
  target <- space_sample_labels("out")
  map <- map_linear(source, target, matrix(c(1, 0), nrow = 1))
  arrays <- list(beta = array(c(10, 20), c(2, 1, 1)),
                 var = array(1, c(2, 1, 1)))
  node <- list(map = map, target_space = target,
               uncertainty = UncertaintyRule("independent"), combine = NULL)
  expect_equal(apply_map_to(node, arrays, source)$arrays$beta[1], 10)
  expect_error(
    apply_map_to(node, arrays, space_sample_labels(c("B", "A"))),
    "declared map source"
  )
  g <- new_gds(arrays, source, "s", "c")
  expect_error(
    compute(map_to(subset(g, sample = 2:1), target, map)),
    "declared map source"
  )
  node$target_space <- space_sample_labels("different")
  expect_error(apply_map_to(node, arrays, source), "declared map target")
})

test_that("voxel masks require unique integral active indices", {
  affine <- diag(4)
  expect_error(space_voxel(c(2, 2, 1), affine, mask_idx = c(1, 1), storage = "packed"),
               "duplicate")
  expect_error(space_voxel(c(2, 2, 1), affine, mask_idx = c(1, 1.5), storage = "packed"),
               "integer")
  expect_error(space_voxel(c(2, 2, 1), affine,
                           mask_bitmap = array(c(TRUE, FALSE, TRUE, FALSE), c(2, 2, 1)),
                           mask_idx = c(1, 2), storage = "packed"),
               "mask_bitmap")
})

test_that("HDF5 preserves positional row data for numeric-looking sample labels", {
  skip_if_not_installed("hdf5r")
  g <- new_gds(
    list(beta = array(1:6, c(3, 2, 1)), var = array(1, c(3, 2, 1))),
    space_sample_labels(c("3", "1", "2")), c("s1", "s2"), "c",
    row_data = data.frame(score = c(42, 75, 30))
  )
  path <- tempfile(fileext = ".h5")
  on.exit(unlink(path), add = TRUE)
  invisible(compute(g, sink = "h5", path = path))
  expect_equal(row_data(gds(path))$score, c(42, 75, 30))
})

test_that("tabular export and import retain synthetic variance provenance", {
  g <- new_gds(
    list(beta = array(1:2, c(1, 2, 1)), var = array(1, c(1, 2, 1))),
    space_sample_labels("roi"), c("s1", "s2"), "c",
    metadata = list(synthetic_var = TRUE)
  )
  tab <- gds_to_tibble(g)
  expect_true(all(tab$.fmrigds_synthetic_var))
  expect_true(isTRUE(compute(gds(tab, format = "tabular"))$metadata$synthetic_var))

  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  .write_gds_csv(g, csv)
  expect_true(isTRUE(compute(gds(csv))$metadata$synthetic_var))
  expect_error(reduce(gds(csv), method = "fixed"), "synthetic")

  skip_if_not_installed("arrow")
  parquet <- tempfile(fileext = ".parquet")
  on.exit(unlink(parquet), add = TRUE)
  .write_gds_parquet(g, parquet)
  expect_true(isTRUE(compute(gds(parquet))$metadata$synthetic_var))
})

test_that("tabular synthetic variance marker must be whole-table logical", {
  df <- data.frame(
    sample = "roi", subject = c("s1", "s2"), contrast = "c",
    beta = 1:2, var = 1,
    .fmrigds_synthetic_var = c(TRUE, FALSE)
  )
  expect_error(gds(df, format = "tabular"), "whole table")
})

test_that("automatic row names stay positional through plan, block and HDF5", {
  ids <- c("3", "1", "2")
  scores <- c(42, 75, 30)
  g <- new_gds(
    list(beta = array(scores, c(3, 1, 1)), var = array(1, c(3, 1, 1))),
    space_sample_labels(ids), "s", "c", row_data = data.frame(score = scores)
  )
  tab <- gds_to_tibble(g, include_col_data = TRUE)
  expect_identical(tab$subject, rep("s", 3))
  plan <- gds(tab, format = "tabular", row_data = data.frame(score = scores))
  for (x in list(g, plan)) {
    f <- tempfile(fileext = ".json")
    save_plan(x, f)
    p <- load_plan(f)
    for (idx in list(1:3, 3:1, c(2,1))) {
      path <- tempfile(fileext = ".h5")
      invisible(compute(p, block = list(sample = idx), sink = "h5", path = path))
      z <- compute(gds(path))
      expect_equal(row_data(z)$score, scores[idx])
      expect_equal(c(assay(z, "beta")), scores[idx])
    }
  }
})
