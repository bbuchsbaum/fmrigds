test_that("compute() applies sample-block fallback when adapter has sample_blocks = FALSE", {
  on.exit(rm("test_nosampleblock", envir = fmrigds:::.adapter_registry), add = TRUE)
  b <- array(c(10, 20, 30, 40, 50, 60), dim = c(3, 2, 1))
  v <- array(1, dim = c(3, 2, 1))
  register_adapter(
    name = "test_nosampleblock",
    detect = function(src) if (is.list(src) && isTRUE(src$kind == "nosb")) 1.0 else FALSE,
    open = function(src, mode = "r", ...) list(beta = b, var = v),
    probe = function(h, ...) {
      probe_contract(list(
        assays = c("beta", "var"),
        dims = gds_dims(sample = 3L, subject = 2L, contrast = 1L),
        subjects = c("s1", "s2"),
        contrasts = "c1",
        space = space_sample_labels(c("v1", "v2", "v3")),
        maps = list(),
        metadata = list(),
        columns = list(),
        row_data = data.frame(score = c(100, 200, 300), row.names = c("v1", "v2", "v3"))
      ))
    },
    read = function(h, assays, block = NULL, ...) {
      # Intentionally ignores block$sample
      list(beta = h$beta, var = h$var)[assays]
    },
    close = function(h) invisible(NULL),
    capabilities = list(sample_blocks = FALSE, subject_blocks = FALSE, contrast_blocks = FALSE)
  )

  p <- gds(list(kind = "nosb"), format = "test_nosampleblock")
  out_perm <- compute(p, block = list(sample = 3:1))
  expect_equal(sample_labels(out_perm), c("v3", "v2", "v1"))
  expect_equal(as.numeric(assay(out_perm, "beta")[, 1, 1]), c(30, 20, 10))
  expect_equal(row_data(out_perm)$score, c(300, 200, 100))

  out_sub <- compute(p, block = list(sample = c(3L, 1L)))
  expect_equal(sample_labels(out_sub), c("v3", "v1"))
  expect_equal(as.numeric(assay(out_sub, "beta")[, 1, 1]), c(30, 10))
})

test_that("cov_tri attachments are invalidated when reduced axes are later narrowed", {
  set.seed(1)
  N <- 8
  subj <- paste0("s", 1:N)
  beta <- array(rnorm(4 * N), c(4, N, 1), dimnames = list(paste0("v", 1:4), subj, "c1"))
  g <- with_col_data(
    as_gds(list(beta = beta, var = array(1, dim(beta)))),
    data.frame(x = rnorm(N), row.names = subj)
  )
  # Same-plan reduce followed by subset must drop the un-subsetted cov_tri attachment
  out <- g |>
    reduce(method = "ols:voxelwise", formula = ~ x, options = list(return_cov = "tri")) |>
    subset(sample = 1:2) |>
    compute()
  att <- metadata(out)$attachments %||% list()
  has_cov_att <- any(vapply(att, function(a) is.list(a) && identical(a$type, "cov_tri"), logical(1)))
  expect_false(has_cov_att)
  # But cov:* assays survived and stay aligned with the 2 remaining samples
  expect_equal(dim(assay(out, "cov:x:x"))[1L], 2L)
})

test_that("exact assay lookup avoids $ partial matching and 1-subject reduce drops stale assays", {
  beta <- array(c(1, 2, 3, 4), dim = c(2, 2, 1))
  var <- array(c(0.25, 0.25, 0.25, 0.25), dim = c(2, 2, 1))
  z_score <- array(c(99, 99, 99, 99), dim = c(2, 2, 1))
  g <- new_gds(
    list(beta = beta, var = var, z_score = z_score),
    space_sample_labels(c("v1", "v2")),
    subjects = c("s1", "s2"),
    contrasts = "c1"
  )
  # Stouffer must NOT silently grab z_score via arrays$z
  expect_error(compute(reduce(g, method = "combine:stouffer")), "Cannot derive z")

  # 1-subject meta:fe must not leak subject-level se/t/df into group result
  g1 <- new_gds(
    list(
      beta = array(c(2, 4), c(2, 1, 1)),
      var = array(c(0.25, 1.0), c(2, 1, 1)),
      se = array(c(999, 999), c(2, 1, 1)),
      custom_subj = array(c(7, 8), c(2, 1, 1))
    ),
    space_sample_labels(c("v1", "v2")),
    subjects = "s1",
    contrasts = "c1"
  )
  out1 <- compute(reduce(g1, method = "meta:fe", options = list(min_subjects = 1L)))
  expect_false("se" %in% names(assays(out1)))
  expect_false("custom_subj" %in% names(assays(out1)))
  expect_equal(as.numeric(assay(out1, "se_g")), c(0.5, 1.0))
})

test_that("examine_group matches eps floor, enforces Wald min_subjects, and handles subject permutation", {
  set.seed(2)
  subj <- paste0("s", 1:5)
  beta <- array(c(1.0, 2.0, 2.5, 3.0, 3.5), dim = c(1, 5, 1))
  var <- array(c(1e-18, 1, 1, 1, 1), dim = c(1, 5, 1))
  g <- new_gds(
    list(beta = beta, var = var),
    space_sample_labels("v1"),
    subjects = subj,
    contrasts = "c1",
    col_data = data.frame(x = c(0, 0, 1, 1, 1), row.names = subj)
  )
  fit <- compute(reduce(g, method = "meta:fe_reg", formula = ~ x, options = list(eps = 1e-2)))
  ex <- examine_group(g, method = "meta:fe_reg", formula = ~ x, options = list(eps = 1e-2))
  expect_equal(
    as.numeric(assay(ex$group_maps, "effect:(Intercept)")),
    as.numeric(assay(fit, "coef:(Intercept)")),
    tolerance = 1e-10
  )

  # meta:re Wald LOO must enforce min_subjects
  g4 <- new_gds(
    list(beta = array(c(1, 2, 3, 4), c(1, 4, 1)), var = array(1, c(1, 4, 1))),
    space_sample_labels("v1"),
    subjects = paste0("s", 1:4),
    contrasts = "c1"
  )
  ex_min <- examine_group(g4, method = "meta:re", options = list(min_subjects = 4L))
  expect_true(all(ex_min$estimand_data$eligible_n == 0L))
})

test_that("HDF5 round-trip preserves full metadata, provenance, and sample_labels_synthetic", {
  skip_if_not_installed("hdf5r")
  b <- array(1:6, c(2, 3, 1))
  v <- array(0.5, c(2, 3, 1))
  g <- as_gds(list(beta = b, var = v), subjects = c("s1", "s2", "s3"), contrasts = "c1")
  g$metadata$notes <- "audit-note"
  g$metadata$units <- list(beta = "pct_signal")
  g$metadata$provenance$log <- c("step1", "step2")

  tf <- tempfile(fileext = ".h5")
  on.exit(unlink(tf), add = TRUE)
  write_out(g, tf, format = "h5") |> compute()
  g2 <- compute(gds(tf, format = "h5"))

  expect_identical(metadata(g2)$notes, "audit-note")
  expect_identical(metadata(g2)$units$beta, "pct_signal")
  expect_true(all(c("step1", "step2") %in% metadata(g2)$provenance$log))
  expect_null(sample_labels(g2))
})

test_that("as_gds.data.frame, gds(existing_gds), align(), and space_subset() preserve integrity", {
  # as_gds.data.frame with beta + se (no var)
  df <- data.frame(
    sample = c("r1", "r2"),
    subject = c("s1", "s1"),
    contrast = c("c1", "c1"),
    beta = c(1.5, 2.5),
    se = c(0.5, 0.25),
    stringsAsFactors = FALSE
  )
  g_df <- as_gds(df)
  expect_true("se" %in% names(assays(g_df)))
  expect_equal(as.numeric(assay(g_df, "beta")), c(1.5, 2.5))

  # gds(existing_gds) preserves row_data and contrast_data
  g_meta <- with_row_data(g_df, data.frame(region = c("A", "B"), row.names = c("r1", "r2")))
  g_meta <- with_contrast_data(g_meta, data.frame(cond = 1L, row.names = "c1"))
  g_round <- compute(gds(g_meta))
  expect_identical(row_data(g_round)$region, c("A", "B"))
  expect_identical(contrast_data(g_round)$cond, 1L)

  # align() rejects reordered source space and save_plan() keeps updated same-name family
  from_sp <- space_sample_labels(c("A", "B"))
  to_sp <- space_sample_labels(c("A", "B"))
  g_ab <- new_gds(
    list(beta = array(c(10, 20), c(2, 1, 1)), var = array(1, c(2, 1, 1))),
    from_sp, subjects = "s1", contrasts = "c1"
  )
  fam1 <- MapFamily("f", from_sp, to_sp, by_subject = list(s1 = diag(2)))
  fam2 <- MapFamily("f", from_sp, to_sp, by_subject = list(s1 = 2 * diag(2)))
  expect_error(compute(align(subset(g_ab, sample = c("B", "A")), fam1)), "source space does not match")

  p <- register_map(as_plan(g_ab), fam1)
  p <- align(p, fam2)
  tf <- tempfile(fileext = ".json")
  on.exit(unlink(tf), add = TRUE)
  save_plan(p, tf)
  p_loaded <- load_plan(tf)
  expect_equal(as.numeric(assay(compute(p_loaded), "beta")), c(20, 40))

  # space_subset subsets space_parcels$lookup
  sp_p <- space_parcels(c("p1", "p2", "p3"), lookup = data.frame(id = 1:3, name = c("p1", "p2", "p3")))
  sp_sub <- space_subset(sp_p, c(3L, 1L))
  expect_equal(sp_sub$labels, c("p3", "p1"))
  expect_equal(sp_sub$lookup$id, c(3L, 1L))

  # mask() must not fabricate se/t on synthetic variance
  g_syn <- new_gds(
    list(beta = array(c(1, NA, 3), c(3, 1, 1)),
         var = structure(array(1, c(3, 1, 1)), synthetic_unit_variance = TRUE)),
    space_sample_labels(c("v1", "v2", "v3")),
    subjects = "s1", contrasts = "c1",
    metadata = list(synthetic_var = TRUE)
  )
  g_masked <- compute(mask(g_syn, MaskPolicy(scope = "group", rule = "intersection")))
  expect_false("se" %in% names(assays(g_masked)))
  expect_false("t" %in% names(assays(g_masked)))
})

test_that("neuroim2 importers handle multi-volume masks, singleton dims, and as_neurovol_list", {
  skip_if_not_installed("neuroim2")
  sp4 <- neuroim2::NeuroSpace(c(2, 2, 1, 2), spacing = c(2, 2, 2))
  a1 <- array(0, c(2, 2, 1, 2))
  a1[1, 1, 1, 2] <- 5.0  # voxel 1 nonzero ONLY in volume 2
  a1[2, 2, 1, 1] <- 3.0
  nv <- neuroim2::NeuroVec(a1, sp4)
  g_nv <- suppressWarnings(as_gds(nv, along = "contrast"))
  expect_equal(length(space(g_nv)$mask_idx), 2L)
  expect_equal(as.numeric(assay(g_nv, "beta")[1, 1, 2]), 5.0)
  expect_null(sample_labels(g_nv))

  # Single-slice 4D NeuroVec in gds_from_neurovol_nested
  g_nested <- suppressWarnings(gds_from_neurovol_nested(
    list(s1 = nv, s2 = nv), contrasts = c("c1", "c2")
  ))
  expect_equal(dim(assay(g_nested, "beta")), c(2L, 2L, 2L))

  # as_neurovol_list respects by = "contrast" and drop_dim = FALSE on 1x1 GDS
  sp3 <- neuroim2::NeuroSpace(c(2, 2, 1), spacing = c(2, 2, 2))
  vol <- neuroim2::NeuroVol(array(c(1, 2, 3, 4), c(2, 2, 1)), sp3)
  g11 <- suppressWarnings(as_gds(vol, subject = "sub1", contrast = "con1"))
  by_c <- as_neurovol_list(g11, by = "contrast", drop_dim = TRUE)
  expect_identical(names(by_c), "con1")
  nested_c <- as_neurovol_list(g11, by = "contrast", drop_dim = FALSE)
  expect_identical(names(nested_c), "con1")
  expect_identical(names(nested_c$con1), "sub1")
})

test_that("catalog write/read handles empty and NA metadata and respects explicit col_data", {
  root <- tempfile("cat_empty_")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  cat0 <- new_image_catalog(
    files = character(0),
    metadata = data.frame(file = character(0), basename = character(0), relpath = character(0), stringsAsFactors = FALSE),
    root_dir = root,
    pattern = "*.nii.gz"
  )
  tf0 <- tempfile(fileext = ".json")
  on.exit(unlink(tf0), add = TRUE)
  write_catalog(cat0, tf0)
  cat0_in <- read_catalog(tf0)
  expect_length(cat0_in$files, 0L)

  f1 <- file.path(root, "sub-01_cope1.nii.gz")
  file.create(f1)
  cat1 <- new_image_catalog(
    files = f1,
    metadata = data.frame(file = f1, basename = basename(f1), relpath = basename(f1), age = NA_real_, stringsAsFactors = FALSE),
    root_dir = root,
    pattern = "*.nii.gz"
  )
  tf1 <- tempfile(fileext = ".json")
  on.exit(unlink(tf1), add = TRUE)
  write_catalog(cat1, tf1)
  cat1_in <- read_catalog(tf1)
  expect_equal(nrow(cat1_in$metadata), 1L)
  expect_true(is.na(cat1_in$metadata$age[1L]))
})
