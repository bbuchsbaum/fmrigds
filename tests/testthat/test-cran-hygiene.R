test_that("vignette nifti-catalog regex maps cope/varcope to beta/var and recovers exact FE estimate", {
  skip_if_not_installed("neuroim2")
  root <- tempfile("cat_fe_")
  dir.create(file.path(root, "sub-01", "stats"), recursive = TRUE)
  dir.create(file.path(root, "sub-02", "stats"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  sp <- neuroim2::NeuroSpace(c(2L, 2L, 2L), spacing = c(2, 2, 2))
  neuroim2::write_vol(neuroim2::NeuroVol(array(1, c(2, 2, 2)), sp),
                      file.path(root, "sub-01", "stats", "cope1.nii.gz"))
  neuroim2::write_vol(neuroim2::NeuroVol(array(1, c(2, 2, 2)), sp),
                      file.path(root, "sub-01", "stats", "varcope1.nii.gz"))
  neuroim2::write_vol(neuroim2::NeuroVol(array(5, c(2, 2, 2)), sp),
                      file.path(root, "sub-02", "stats", "cope1.nii.gz"))
  neuroim2::write_vol(neuroim2::NeuroVol(array(4, c(2, 2, 2)), sp),
                      file.path(root, "sub-02", "stats", "varcope1.nii.gz"))

  cat_obj <- image_catalog(
    root = root,
    pattern = "sub-*/stats/*.nii.gz",
    path_regex = "sub-(?<subject>[^/]+)"
  ) |>
    map_assays(
      beta = "^cope1[.]nii",
      var  = "^varcope1[.]nii"
    )

  res <- as_gds(cat_obj) |> reduce(method = "fixed") |> compute()
  # Weighted mean: (1/1 * 1 + 1/4 * 5) / (1 + 1/4) = 2.25 / 1.25 = 1.8
  expect_equal(as.numeric(assay(res, "beta")), rep(1.8, 8L), tolerance = 1e-6)
})

test_that("summary.image_catalog returns structured S3 summary and prints cleanly", {
  root <- tempfile("cat_sum_")
  dir.create(file.path(root, "sub-01"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  file.create(file.path(root, "sub-01", "cope1.nii.gz"))

  cat_obj <- image_catalog(
    root = root,
    pattern = "sub-*/*.nii.gz",
    path_regex = "sub-(?<subject>[^/]+)"
  ) |>
    map_assays(beta = "^cope1[.]nii")

  s <- summary(cat_obj)
  expect_s3_class(s, "summary.image_catalog")
  expect_identical(s$n_files, 1L)
  out <- capture.output(print(s))
  expect_true(any(grepl("Image Catalog Summary", out)))
  expect_true(any(grepl("Total files: 1", out)))
})

test_that("explain_plan supports quiet = TRUE without printing", {
  d <- data.frame(sample = "ROI", subject = c("a", "b"), contrast = "task",
                  beta = c(2, 4), var = c(1, 2))
  p <- gds(d, format = "tabular") |> reduce(method = "fixed")
  out <- capture.output(tab <- explain_plan(p, quiet = TRUE))
  expect_length(out, 0L)
  expect_s3_class(tab, "data.frame")
  expect_equal(nrow(tab), 1L)
})

test_that("conditional fmridataset S3 registration does not error on load", {
  skip_if_not_installed("fmridataset")
  expect_no_error(loadNamespace("fmridataset"))
  expect_true(isNamespaceLoaded("fmrigds"))
})
