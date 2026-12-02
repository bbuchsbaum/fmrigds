.spatial_paths <- function(g, m, rule = UncertaintyRule()) {
  target <- space_sample_labels(paste0("v", seq_len(nrow(m))))
  family <- MapFamily("test", space(g), target, by_subject = list(s1 = list(matrix = m)),
                      uncertainty = rule)
  list(map = map_to(g, target, map_linear(space(g), target, m, uncertainty = rule)),
       align = align(g, family))
}

test_that("only contributing voxels affect each mapped assay", {
  a <- function(x) array(x, c(3, 1, 1))
  g <- new_gds(list(beta = a(c(3, NA, 2)), var = a(c(1, 4, NA)), df = a(50)),
               space_sample_labels(letters[1:3]), "s1", "task")
  m <- Matrix::sparseMatrix(i = c(1, 1, 2, 3), j = c(1, 2, 2, 3), x = c(1, 0, -2, 1))
  for (op in list(m, as.matrix(m))) {
    for (plan in .spatial_paths(g, op)) {
      out <- assays(compute(plan))
      expect_equal(as.numeric(out$beta), c(3, NA, 2))
      expect_equal(as.numeric(out$var), c(1, 16, NA))
      expect_equal(as.numeric(out$df), c(50, 50, NA))
    }
  }
})

test_that("spatial correlation alone does not determine residual df", {
  a <- function(x) array(x, c(2, 1, 1))
  g <- new_gds(list(beta = a(2), var = a(1), df = a(100), p = a(.5)),
               space_sample_labels(letters[1:2]), "s1", "task")
  provider <- function(idx) matrix(1, length(idx), length(idx))
  for (m in list(matrix(c(.5, .5), 1), Matrix::Matrix(matrix(.5, 1, 2), sparse = TRUE))) {
    for (plan in .spatial_paths(g, m, UncertaintyRule("cov_provider", cov_provider = provider))) {
      out <- assays(compute(plan))
      expect_equal(as.numeric(out$var), 1)
      expect_false(any(c("df", "p", "z") %in% names(out)))
    }
    shared <- UncertaintyRule("cov_provider", "shared", cov_provider = provider)
    for (plan in .spatial_paths(g, m, shared)) {
      out <- assays(compute(plan))
      expect_equal(as.numeric(out$beta), 2)
      expect_equal(as.numeric(out$df), 100)
      expect_equal(as.numeric(out$p), 2 * pt(-2, 100))
    }
  }
  g$assays$df[2] <- 90
  for (plan in .spatial_paths(g, m, shared)) expect_error(compute(plan), "df differ")
  for (mode in c("kernel", "none")) {
    for (plan in .spatial_paths(g, m, UncertaintyRule(mode, kernel = identity))) {
      expect_error(compute(plan), paste("Unsupported uncertainty mode:", mode))
    }
  }
})

test_that("whole-volume identity maps operate on stored entries", {
  skip_if_not(exists("mem.maxVSize", baseenv()), "Requires a vector heap limit")
  limit <- mem.maxVSize()
  on.exit(mem.maxVSize(limit))
  mem.maxVSize(min(limit, 2048))
  n <- 84028L
  m <- Matrix::sparseMatrix(i = seq_len(n), j = seq_len(n), x = 1)
  g <- new_gds(list(beta = array(seq_len(n), c(n, 1, 1)), var = array(1, c(n, 1, 1))),
               space_sample_labels(as.character(seq_len(n))), "s1", "task")
  for (plan in .spatial_paths(g, m)) {
    expect_equal(as.numeric(assay(compute(plan), "beta")), as.numeric(seq_len(n)))
  }
})

test_that("sparse maps round-trip through plan files", {
  m <- Matrix::sparseMatrix(i = c(1, 2), j = c(3, 1), x = c(-1, 2))
  plan <- gds_plan(gds_source("tabular", list(path = "dummy"), list()))
  plan$nodes <- list(op_map(space_sample_labels(c("a", "b")), m, UncertaintyRule()))
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file))
  save_plan(plan, file)
  restored <- load_plan(file)$nodes[[1]]$map
  expect_s4_class(restored, "sparseMatrix")
  expect_equal(as.matrix(restored), as.matrix(m))
})

test_that("sparse evidence combiners use the same nonzero support as dense maps", {
  m <- matrix(c(1, 2, 0, 0, 0, 0), 2, byrow = TRUE)
  z <- array(c(-1, 3, NA), c(3, 1, 1))
  g <- new_gds(list(z = z), space_sample_labels(letters[1:3]), "s1", "task")
  target <- space_sample_labels(c("combined", "empty"))
  for (method in c("stouffer", "fisher")) {
    dense <- compute(map_to(g, target, m, combine = method))
    sparse <- compute(map_to(g, target, Matrix::Matrix(m, sparse = TRUE), combine = method))
    expect_equal(assays(sparse), assays(dense))
    expect_true(is.finite(assay(sparse, "z")[1]))
    expect_true(is.na(assay(sparse, "z")[2]))
  }
})
