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

test_that("mask_exec subject scope, custom errors, dense voxel, and non-beta paths work", {
  beta <- array(c(1, NA, 2, 3, 4, 5, 6, NA), dim = c(2, 2, 2))
  var <- array(0.1, dim = c(2, 2, 2))
  sp_vox <- space_voxel(c(2L, 1L, 1L), diag(4), storage = "dense")
  g_vox <- as_gds(list(beta = beta, var = var), space = sp_vox,
                  subjects = c("s1", "s2"), contrasts = c("c1", "c2"))

  # subject scope: intersection, union, threshold
  m_u <- mask(g_vox, MaskPolicy(scope = "subject", rule = "union")) |> compute()
  expect_equal(dim(assay(m_u, "beta"))[1L], 2L)
  expect_identical(space(m_u)$storage, "packed")
  m_t <- mask(g_vox, MaskPolicy(scope = "subject", rule = "threshold", threshold = 0.5)) |> compute()
  expect_equal(dim(assay(m_t, "beta"))[1L], 2L)
  m_i <- mask(g_vox, MaskPolicy(scope = "subject", rule = "intersection")) |> compute()
  expect_equal(dim(assay(m_i, "beta"))[1L], 1L)
  g_all_na <- as_gds(list(beta = array(NA_real_, c(2, 2, 1)), var = array(0.1, c(2, 2, 1))),
                     subjects = c("s1", "s2"), contrasts = "c1")
  expect_error(
    mask(g_all_na, MaskPolicy(scope = "subject", rule = "intersection")) |> compute(),
    "Mask removed all samples"
  )

  # custom rule errors
  expect_error(
    mask(g_vox, MaskPolicy(rule = "custom", custom = "not_a_fn")) |> compute(),
    "requires a function"
  )
  expect_error(
    mask(g_vox, MaskPolicy(rule = "custom", custom = function(a) TRUE)) |> compute(),
    "vector of length sample"
  )

  # non-beta assay fallback (.finite_mask)
  g_z <- as_gds(list(z = array(c(1, NA, 2, 3), c(2, 2, 1))),
                subjects = c("s1", "s2"), contrasts = "c1")
  m_z <- mask(g_z, MaskPolicy(rule = "intersection")) |> compute()
  expect_equal(dim(assay(m_z, "z"))[1L], 1L)
})

test_that("h5 helpers handle empty character datasets, fallback dataset discovery, and legacy alignments", {
  skip_if_not_installed("hdf5r")
  tf <- tempfile(fileext = ".h5")
  on.exit(unlink(tf), add = TRUE)
  h5 <- hdf5r::H5File$new(tf, mode = "w")
  grp <- h5$create_group("g")
  fmrigds:::.h5_create_character_dataset(grp, "empty_ch", character(0))
  fmrigds:::.h5_create_character_dataset(grp, "nonempty_ch", c("a", "b"))
  expect_identical(fmrigds:::.h5_first_dataset_in_group(h5, "/g"), "/g/empty_ch")
  empty_grp <- h5$create_group("empty_g")
  expect_true(is.na(fmrigds:::.h5_first_dataset_in_group(h5, "/empty_g")))

  # Legacy serialized alignment: warn when untrusted, read when trusted
  fam <- OrthogonalFamily(
    name = "rot",
    from_space = space_basis(2, "a"),
    to_space = space_basis(2, "b"),
    matrices_by_subject = list(s1 = diag(2))
  )
  con <- textConnection(NULL, "w", local = TRUE)
  serialize(fam, con, ascii = TRUE)
  ser_lines <- textConnectionValue(con)
  close(con)
  alg <- h5$create_group("gds")$create_group("alignments")$create_group("rot")
  alg$create_dataset("serialized", ser_lines)

  expect_warning(
    res_untrusted <- fmrigds:::.h5_read_alignments(h5, trusted = FALSE),
    "Skipping legacy R-serialized"
  )
  expect_length(res_untrusted, 0L)
  res_trusted <- fmrigds:::.h5_read_alignments(h5, trusted = TRUE)
  expect_s3_class(res_trusted$rot, "gds_map_family")
  h5$close_all()
})

test_that("examination plot variants render cleanly without non-ASCII pdf failures", {
  skip_if_not_installed("ggplot2")
  set.seed(12)
  subs <- paste0("sub-", 1:8)
  cd <- data.frame(group = factor(rep(c("ctrl", "pat"), each = 4)), row.names = subs)
  beta <- array(rnorm(12 * 8, sd = 0.2), c(12, 8, 1))
  beta[, cd$group == "pat", 1] <- beta[, cd$group == "pat", 1] + 0.5
  g <- as_gds(list(beta = beta, var = array(0.1, dim(beta))),
              subjects = subs, contrasts = "task", col_data = cd)
  exam <- examine_group(as_plan(g) |> reduce(method = "meta:re_reg", formula = ~ group),
                        estimands = "grouppat",
                        control = examination_control(retain_n = 2L))
  pdf_path <- tempfile(fileext = ".pdf")
  on.exit(unlink(pdf_path), add = TRUE)
  grDevices::pdf(pdf_path)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(print(plot(exam)), "ggplot")
  expect_s3_class(print(plot(exam, type = "heatmap")), "ggplot")
  expect_s3_class(print(plot(exam, type = "embedding")), "ggplot")
  expect_s3_class(print(plot(exam, subject = exam$config$retained_subjects[1])), "ggplot")
})
