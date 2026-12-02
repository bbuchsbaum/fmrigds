.strict_reducer_options_gds <- function() {
  beta <- c(-1, 0.3, 1.1, 2.8, 1.4, 0.2)
  var <- c(0.1, 0.5, 0.2, 0.8, 0.3, 0.1)
  new_gds(
    list(
      beta = array(beta, c(1L, length(beta), 1L)),
      var = array(var, c(1L, length(var), 1L))
    ),
    space_sample_labels("voxel"),
    paste0("s", seq_along(beta)),
    "task"
  )
}

test_that("compute rejects unsupported reducer options through the public reduce path", {
  g <- .strict_reducer_options_gds()

  default <- compute(reduce(g, "random"))
  named_wald <- compute(reduce(g, "random", options = list(inference = c(test = "wald"))))
  expect_identical(assay(named_wald, "p_g"), assay(default, "p_g"))

  expect_error(
    compute(reduce(
      g,
      method = "random",
      options = list(inference = "knapp-hartung")
    )),
    "Invalid option 'inference'"
  )
  expect_error(
    compute(reduce(
      g,
      method = "random",
      options = list(not_an_option = TRUE)
    )),
    "Unknown reducer option\\(s\\): 'not_an_option'"
  )
  expect_error(
    compute(reduce(
      g,
      method = "random",
      options = list(inference = c("wald", "HK"))
    )),
    "Invalid option 'inference'"
  )

  # `eps` is a supported common option rather than a method-specific enum.
  expect_s3_class(
    compute(reduce(g, method = "random", options = list(eps = 1e-8))),
    "gds"
  )
})

test_that("custom reducers can explicitly accept extension options", {
  name <- "test:strict_options_extension"
  on.exit(rm(list = name, envir = fmrigds:::.gds_reducers), add = TRUE)
  register_reducer(
    name = name,
    fun = function(beta, var, X, z, p, df, df1, df2, opts) {
      list(beta_g = colMeans(beta) + opts$plugin_offset, var_g = rep(1, ncol(beta)))
    },
    requires = "beta",
    provides = c("beta_g", "var_g"),
    options_schema = list(modes = c("left", "right")),
    allow_unknown_options = TRUE
  )

  out <- compute(reduce(
    .strict_reducer_options_gds(),
    method = name,
    options = list(plugin_offset = 2, modes = c("left", "right"))
  ))
  expect_equal(as.numeric(assay(out, "beta_g")), mean(c(-1, 0.3, 1.1, 2.8, 1.4, 0.2)) + 2)
})

test_that("Stouffer accepts explicit numeric subject weights", {
  z <- array(c(-1, 3), c(1, 2, 1))
  g <- new_gds(list(z = z), space_sample_labels("v"), c("a", "b"), "task")
  out <- compute(reduce(g, "stouffer", options = list(weights = c(2, 1))))
  expect_equal(as.numeric(assay(out, "z_g")), 1 / sqrt(5))
  expect_error(compute(reduce(g, "stouffer", options = list(weights = 1))), "per subject")
})
