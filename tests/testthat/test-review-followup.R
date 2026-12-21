test_that("custom reducers declare subject positions or fail on ambiguous blocks", {
  g <- new_gds(list(beta = array(1:8, c(2,4,1)), var = array(1, c(2,4,1))),
               space_sample_labels(c("a", "b")), letters[1:4], "task")
  name <- "test:axis_weights"
  on.exit(rm(list = name, envir = .gds_reducers), add = TRUE)
  register <- function(axes) register_reducer(
    name, function(beta, var, X, z, p, df, df1, df2, opts)
      list(beta_g = colSums(beta * opts$w) / sum(opts$w)),
    requires = "beta", provides = "beta_g", options_schema = list(w = NULL),
    subject_options = axes
  )
  register(integer())
  p <- reduce(g, name, options = list(w = c(1,0,0,0)))
  expect_error(compute(p, block = list(subject = 4:1)), "subject_options")
  register(c(w = 1L))
  for (j in list(4:1, c(3,1))) {
    expect_equal(c(assay(compute(p, block = list(subject = j)), "beta_g")), c(1,2))
  }
})

test_that("tabular plans use default adapter columns when omitted", {
  d <- data.frame(sample = "x", subject = c("a", "b"), contrast = "task", beta = 1:2, var = 1)
  p <- gds(d, format = "tabular")
  p$meta$adapter_columns <- NULL
  expect_equal(c(assay(compute(p), "beta")), 1:2)
})

test_that("probe edits affect a plan digest", {
  x <- new_gds(list(beta = array(1:2, c(1,2,1)), var = array(1, c(1,2,1))),
               space_sample_labels("a"), c("a","b"), "task")
  p <- as_plan(x)
  q <- p
  q$source$probe$mask_idx <- 2L
  expect_false(identical(digest_plan(p), digest_plan(q)))
})

test_that("a tabular plan detects changes to variance provenance", {
  f <- tempfile(fileext = ".csv")
  d <- data.frame(sample = "a", subject = c("a", "b"), contrast = "task", beta = 1:2, var = 1)
  utils::write.csv(d, f, row.names = FALSE)
  plan <- reduce(gds(f), "fixed")
  d$.fmrigds_synthetic_var <- TRUE
  utils::write.csv(d, f, row.names = FALSE)
  expect_error(compute(plan), "variance provenance changed")
})

test_that("fmristore detects changed axes at compute time", {
  f <- tempfile(fileext = ".h5")
  generate_parcellated_fixture(f, n_time_run1 = 4, n_time_run2 = 4)
  p <- gds(f, format = "fmristore", temporal_policy = "mean")
  expect_length(subjects(compute(p)), 2)
  h <- hdf5r::H5File$new(f, mode = "r+")
  tryCatch(h$link_delete("/scans/run2"), finally = h$close_all())
  expect_error(compute(p), "axis changed")
})
