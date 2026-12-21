test_that("saved memory plans retain realised GDS sources and factor references", {
  g <- new_gds(
    assays = list(
      beta = array(c(1, 2, 4, 8), dim = c(1, 4, 1)),
      var = array(1, dim = c(1, 4, 1))
    ),
    space = space_sample_labels("ROI_1"),
    subjects = paste0("s", 1:4),
    contrasts = "task"
  )
  group <- factor(c("treatment", "treatment", "control", "control"),
    levels = c("treatment", "control"))
  plan <- reduce(with_col_data(g, data.frame(group = group,
    row.names = subjects(g))), "ttest:welch", formula = ~ group)
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)

  save_plan(plan, file)
  restored <- load_plan(file)

  expect_s3_class(restored$source$source, "gds")
  expect_identical(levels(col_data(restored)$group), c("treatment", "control"))
  expect_equal(
    assay(compute(restored), "beta_g"),
    assay(compute(plan), "beta_g")
  )
})

test_that("serialized plan data frames retain missing values", {
  data <- data.frame(
    numeric = c(1, NA_real_),
    logical = c(TRUE, NA),
    character = c("observed", NA_character_),
    group = factor(c("reference", NA), levels = c("reference", "other")),
    row.names = c("s1", "s2")
  )
  restored <- fmrigds:::.deserialize_data_frame(fmrigds:::.json_simplify(
    jsonlite::parse_json(jsonlite::toJSON(
      fmrigds:::.serialize_data_frame(data), auto_unbox = TRUE, digits = NA
    ), simplifyVector = FALSE)
  ))

  expect_identical(is.na(restored), is.na(data))
  expect_identical(levels(restored$group), levels(data$group))
})

test_that("saved plans retain typed adapter columns and permutation signs", {
  data <- data.frame(
    parcel = rep("ROI_1", 6),
    participant = paste0("s", 1:6),
    condition = "task",
    estimate = c(-2, -1, 0.5, 1, 2, 3),
    variance = 1
  )
  signs <- matrix(c(1, -1, -1, 1, 1, -1), nrow = 1, ncol = 6)
  plan <- gds(
    data,
    effect_cols = list(beta = "estimate", var = "variance"),
    subject_col = "participant", sample_col = "parcel", contrast_col = "condition"
  ) |> reduce("perm:onesample", options = list(signs = signs))
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)

  save_plan(plan, file)
  restored <- load_plan(file)

  expect_identical(restored$meta$adapter_columns, plan$meta$adapter_columns)
  expect_identical(restored$nodes[[1]]$options$signs, signs)
  expect_equal(assay(compute(restored), "p_perm"), assay(compute(plan), "p_perm"))
})

test_that("saved NIfTI plans retain probe geometry needed for rereading", {
  skip_if_not_installed("RNifti")
  skip_if_not_installed("neuroim2")
  directory <- tempfile("plan-nifti-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  files <- file.path(directory, paste0("sub-0", 1:2, "_beta.nii"))
  for (i in seq_along(files)) RNifti::writeNifti(array(i, c(2, 2, 2)), files[[i]])
  plan <- gds(list(beta = files), format = "nifti")
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)

  save_plan(plan, file)
  restored <- load_plan(file)

  expect_identical(restored$source$probe$mask_idx, plan$source$probe$mask_idx)
  expect_identical(restored$source$probe$spatial_dim, plan$source$probe$spatial_dim)
  expect_identical(restored$source$probe$n_contrasts, plan$source$probe$n_contrasts)
  .reset_synthetic_variance_warning()
  expect_warning(
    restored_beta <- assay(compute(restored), "beta"),
    "synthetic placeholder",
    fixed = TRUE
  )
  expect_equal(restored_beta, assay(compute(plan), "beta"))
})

test_that("save_plan refuses function-valued source specifications and options", {
  source <- gds_source("memory", list(value = function() NULL), list())
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)

  expect_error(save_plan(as_plan(source), file), "source specification containing a function")
  plan <- as_plan(gds_source("tabular", "dummy.csv", list()))
  plan$nodes <- list(fmrigds:::op_reduce("fixed", "1/var", "contrast", options = list(callback = identity)))
  expect_error(save_plan(plan, file), "reduce options containing a function")
})

test_that("new plan JSON contains typed data rather than R serializations", {
  signs <- matrix(c(1, -1, 1, -1), nrow = 1)
  plan <- gds_plan(gds_source("tabular", list(path = "dummy.csv"), list()))
  plan$nodes <- list(op_reduce("perm:onesample", "1/var", "contrast", options = list(signs = signs)))
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)

  save_plan(plan, file)
  json <- jsonlite::read_json(file, simplifyVector = FALSE)
  expect_identical(as.integer(json$digest_version), 2L)
  expect_false(grepl("__r_serialized__", paste(readLines(file), collapse = ""), fixed = TRUE))
  expect_identical(load_plan(file)$nodes[[1]]$options$signs, signs)
})

test_that("legacy R-serialized payloads require an explicit trust opt-in", {
  payload <- list(`__r_serialized__` = "not-a-serialized-object")
  expect_error(fmrigds:::.deserialize_plan_value(payload), "source and option payloads are unsupported")
  expect_error(fmrigds:::.deserialize_map_families(list(old = payload)), "map family refused")
  expect_error(fmrigds:::.deserialize_map_families(list(old = payload), trusted = TRUE))
})

test_that("unversioned plans accept both historical digest layouts", {
  plan <- gds_plan(gds_source("tabular", list(path = "dummy.csv"), list()))
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)
  save_plan(plan, file)
  data <- jsonlite::read_json(file, simplifyVector = FALSE)
  data$digest_version <- NULL
  data$digest <- fmrigds:::.legacy_digest_plan(plan, include_tables = TRUE)
  jsonlite::write_json(data, file, auto_unbox = TRUE, pretty = TRUE, null = "null")

  expect_silent(load_plan(file))
})

test_that("typed arrays retain column-major layout, missingness, and singleton dimnames", {
  value <- array(c(1, NA_real_, 3, 4, 5, 6), dim = c(2, 3, 1),
    dimnames = list(sample = c("a", "b"), subject = c("s1", "s2", "s3"), contrast = "task"))
  restored <- fmrigds:::.deserialize_plan_value(fmrigds:::.json_simplify(
    jsonlite::parse_json(jsonlite::toJSON(
      fmrigds:::.serialize_plan_value(value, "array"), auto_unbox = TRUE, null = "null"
    ), simplifyVector = FALSE)
  ))

  expect_identical(restored, value)
})

test_that("a changed probe is detected in saved JSON", {
  p <- gds(data.frame(sample = "roi", subject = c("a", "b"), contrast = "task",
                      beta = 1:2, var = 1), format = "tabular")
  p$source$probe$mask_idx <- 1L
  file <- tempfile(fileext = ".json")
  save_plan(p, file)
  expect_silent(load_plan(file))
  data <- jsonlite::read_json(file)
  data$source$probe$mask_idx <- 2L
  jsonlite::write_json(data, file, auto_unbox = TRUE, null = "null")
  expect_warning(load_plan(file), "digest mismatch")
  data$digest_version <- 2.5
  jsonlite::write_json(data, file, auto_unbox = TRUE, null = "null")
  expect_error(load_plan(file), "Unsupported plan digest")
})

test_that("dense legacy and symmetric sparse operators preserve their entries", {
  mat <- matrix(c(2, 1, 1, 3), 2)
  expect_equal(.deserialize_map_object(list(matrix = .matrix_to_json(mat))), mat)
  sparse <- Matrix::forceSymmetric(Matrix::Matrix(mat, sparse = TRUE))
  expect_equal(as.matrix(.deserialize_map_object(.serialize_map_object(sparse))), mat)
})

test_that("legacy serialized map families are read only with explicit trust", {
  family <- MapFamily("align", space_parcels("source"), space_parcels("target"),
                      type = "linear", by_subject = list(s1 = matrix(1)))
  legacy <- list(align = .serialize_map_family_lines(family))
  expect_error(.deserialize_map_families(legacy), "map family refused")
  expect_equal(.deserialize_map_families(legacy, trusted = TRUE)$align, family)
})
