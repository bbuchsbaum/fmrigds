.frame_dep_available <- function(package) {
  minimum <- c(fmridataset = "0.12.0", multidesign = "0.2.0")
  requireNamespace(package, quietly = TRUE) &&
    utils::packageVersion(package) >= minimum[[package]]
}

# fmridataset and multidesign are Suggests: every frame entry point checks
# for them before touching their namespaces.
.require_frame_deps <- function(what = "Frame-native group analysis") {
  pkgs <- c("fmridataset", "multidesign")
  missing <- pkgs[!vapply(pkgs, .frame_dep_available, logical(1))]
  if (length(missing)) {
    stop(
      what, " requires the suggested package",
      if (length(missing) > 1L) "s " else " ",
      paste0("'", missing, "'", collapse = " and "),
      ", which ", if (length(missing) > 1L) "are" else "is",
      " missing or outdated. Install from R-universe, e.g. install.packages(c(",
      paste0("\"", missing, "\"", collapse = ", "),
      "), repos = c(\"https://bbuchsbaum.r-universe.dev\", \"https://cloud.r-project.org\")).",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Frames and synchronized views both expose view-aware assay descriptors, so
# reads always address local (frame-relative) positions.
.frame_fit_selection <- function(frame) {
  list(
    base = frame,
    observations = seq_len(nrow(frame)),
    features = seq_len(ncol(frame))
  )
}

.frame_random_intercept_only <- function(compiled) {
  formula <- compiled$random_formula
  if (is.null(formula)) {
    stop("Frame group fitting requires a random-intercept formula.", call. = FALSE)
  }
  rhs <- formula[[2L]]
  if (!is.call(rhs) || !identical(rhs[[1L]], as.name("|"))) {
    stop("Frame group fitting requires random syntax `~ 1 | group`.", call. = FALSE)
  }
  if (!identical(rhs[[2L]], 1)) {
    stop("The walking-skeleton fitter supports a random intercept only.", call. = FALSE)
  }
  grouping <- multidesign::grouping_data(compiled)
  if (ncol(grouping) != 1L || anyNA(grouping[[1L]])) {
    stop("A random-intercept fit requires one complete grouping variable.", call. = FALSE)
  }
  factor(grouping[[1L]], levels = unique(grouping[[1L]]))
}

# O(N) closed-form Sherman-Morrison GLS for diagonal + random-intercept
# covariance V_g = diag(d_g) + tau2 * 1 1^T (avoids building dense N x N V
# and O(N^3) chol(V) on every optimizer evaluation).
.frame_ri_gls <- function(y, sampling_var, X, groups, variances, fit) {
  tau2 <- variances[[1L]]
  residual_var <- variances[[2L]]
  d <- sampling_var + residual_var
  if (any(!is.finite(d) | d <= 0) || !is.finite(tau2) || tau2 < 0) {
    return(NULL)
  }
  gid <- if (is.integer(groups)) groups else as.integer(droplevels(factor(groups)))
  dinv <- 1 / d
  s_g <- as.numeric(rowsum(dinv, gid, reorder = TRUE))
  denom <- 1 + tau2 * s_g
  if (any(!is.finite(denom) | denom <= 0)) {
    return(NULL)
  }
  logdet_v <- sum(log(d)) + sum(log(denom))
  gamma_g <- tau2 / denom

  # V^{-1} X and V^{-1} y via Sherman-Morrison per group
  dinv_X <- X * dinv
  dinv_y <- y * dinv
  if (tau2 > 0) {
    sum_dinv_X <- rowsum(dinv_X, gid, reorder = TRUE)
    sum_dinv_y <- as.numeric(rowsum(dinv_y, gid, reorder = TRUE))
    Vinv_X <- dinv_X - (dinv * gamma_g[gid]) * sum_dinv_X[gid, , drop = FALSE]
    Vinv_y <- dinv_y - (dinv * gamma_g[gid]) * sum_dinv_y[gid]
  } else {
    Vinv_X <- dinv_X
    Vinv_y <- dinv_y
  }

  information <- crossprod(X, Vinv_X)
  information <- 0.5 * (information + t(information))
  chol_information <- tryCatch(chol(information), error = function(e) NULL)
  if (is.null(chol_information)) {
    return(NULL)
  }
  covariance <- chol2inv(chol_information)
  XtVinv_y <- crossprod(X, Vinv_y)
  coefficient <- as.numeric(covariance %*% XtVinv_y)
  # residual' V^{-1} residual = y' V^{-1} y - coef' X' V^{-1} y (or direct)
  residual <- as.numeric(y - X %*% coefficient)
  dinv_r <- residual * dinv
  if (tau2 > 0) {
    sum_dinv_r <- as.numeric(rowsum(dinv_r, gid, reorder = TRUE))
    quad <- sum(residual * dinv_r) - sum(gamma_g * (sum_dinv_r^2))
  } else {
    quad <- sum(residual * dinv_r)
  }
  objective <- logdet_v + max(quad, 0)
  if (identical(fit, "REML")) {
    objective <- objective + 2 * sum(log(diag(chol_information)))
  }
  list(
    objective = objective,
    coefficient = coefficient,
    covariance = covariance
  )
}

.frame_ri_starts <- function(y, sampling_var) {
  observed <- stats::var(y)
  sampling <- stats::median(sampling_var)
  excess <- max(observed - sampling, observed * 0.1, 1e-8)
  base <- log(c(0.65 * excess, 0.35 * excess))
  list(base, c(-12, base[[2L]]), c(base[[1L]], -12), c(-6, -6))
}

.fit_frame_ri_feature <- function(y, sampling_var, X, groups, fit = "REML") {
  valid <- is.finite(y) & is.finite(sampling_var) & sampling_var > 0 &
    stats::complete.cases(X) & !is.na(groups)
  y <- y[valid]
  sampling_var <- sampling_var[valid]
  X <- X[valid, , drop = FALSE]
  groups <- droplevels(groups[valid])
  p <- ncol(X)
  if (length(y) <= p || nlevels(groups) < 2L || qr(X)$rank < p) {
    return(NULL)
  }
  gid <- as.integer(groups)

  objective <- function(parameters) {
    if (!all(is.finite(parameters))) {
      return(Inf)
    }
    gls <- .frame_ri_gls(
      y,
      sampling_var,
      X,
      gid,
      variances = exp(parameters),
      fit = fit
    )
    if (is.null(gls) || !is.finite(gls$objective)) Inf else gls$objective
  }
  best <- NULL
  for (start in .frame_ri_starts(y, sampling_var)) {
    candidate <- tryCatch(
      stats::optim(
        start,
        objective,
        method = "L-BFGS-B",
        lower = c(-20, -20),
        upper = c(10, 10),
        control = list(maxit = 300, factr = 1e7)
      ),
      error = function(e) NULL
    )
    if (is.null(candidate) || !is.finite(candidate$value)) next
    if (is.null(best) || candidate$value < best$value) best <- candidate
  }
  if (is.null(best)) {
    return(NULL)
  }

  variances <- exp(best$par)
  gls <- .frame_ri_gls(y, sampling_var, X, gid, variances, fit)
  standard_error <- sqrt(diag(gls$covariance))
  statistic <- gls$coefficient / standard_error
  degrees_freedom <- max(length(y) - p, 1L)
  list(
    coefficient = gls$coefficient,
    standard_error = standard_error,
    statistic = statistic,
    p_value = 2 * stats::pt(-abs(statistic), df = degrees_freedom),
    vc_intercept = variances[[1L]],
    vc_resid = variances[[2L]],
    log_likelihood = -0.5 * gls$objective,
    degrees_freedom = degrees_freedom,
    converged = identical(best$convergence, 0L)
  )
}

.frame_fit_block_size <- function(n_observation, n_feature, n_input_arrays,
                                  memory_budget, block_size) {
  if (!is.numeric(memory_budget) || length(memory_budget) != 1L ||
    !is.finite(memory_budget) || memory_budget <= 0) {
    stop("`memory_budget` must be one positive finite byte count.", call. = FALSE)
  }
  bytes_per_feature <- max(8 * n_observation * n_input_arrays, 1)
  maximum <- floor(memory_budget / bytes_per_feature)
  if (maximum < 1L) {
    stop(
      "`memory_budget` cannot hold one required assay feature block.",
      call. = FALSE
    )
  }
  if (is.null(block_size)) {
    return(as.integer(min(n_feature, maximum)))
  }
  block_size <- as.integer(block_size)
  if (length(block_size) != 1L || is.na(block_size) || block_size < 1L) {
    stop("`block_size` must be one positive integer.", call. = FALSE)
  }
  if (block_size > maximum) {
    stop("`block_size` exceeds the requested memory_budget.", call. = FALSE)
  }
  min(block_size, n_feature)
}

.frame_result_rows <- function(coefficient_names) {
  data.frame(
    .obs_id = c(coefficient_names, "vc_intercept", "vc_resid"),
    result_type = c(
      rep("fixed_effect", length(coefficient_names)),
      "variance_component",
      "variance_component"
    ),
    term = c(coefficient_names, "random_intercept", "residual"),
    stringsAsFactors = FALSE
  )
}

.frame_fixed_result_rows <- function(coefficient_names) {
  data.frame(
    .obs_id = coefficient_names,
    result_type = rep("fixed_effect", length(coefficient_names)),
    term = coefficient_names,
    stringsAsFactors = FALSE
  )
}

.fit_frame_ri_knownvar_block <- function(arrays, design, options) {
  beta <- arrays$beta
  sampling_variance <- arrays$var
  X <- design$X
  groups <- design$groups
  fit_mode <- match.arg(options$fit %||% "REML", c("REML", "ML"))
  coefficient_names <- colnames(X) %||% paste0("X", seq_len(ncol(X)))
  rows <- .frame_result_rows(coefficient_names)
  n_result <- nrow(rows)
  n_feature <- ncol(beta)
  estimate <- matrix(NA_real_, nrow = n_result, ncol = n_feature)
  std_error <- matrix(NA_real_, nrow = n_result, ncol = n_feature)
  statistic <- matrix(NA_real_, nrow = n_result, ncol = n_feature)
  p_value <- matrix(NA_real_, nrow = n_result, ncol = n_feature)
  converged <- logical(n_feature)
  log_likelihood <- rep(NA_real_, n_feature)
  n_obs <- integer(n_feature)

  nonpositive <- is.finite(sampling_variance) & sampling_variance <= 0
  if (any(nonpositive)) {
    stop("Known sampling variances must be strictly positive when finite.",
      call. = FALSE
    )
  }
  for (feature in seq_len(n_feature)) {
    valid <- is.finite(beta[, feature]) &
      is.finite(sampling_variance[, feature]) &
      sampling_variance[, feature] > 0 &
      stats::complete.cases(X) & !is.na(groups)
    n_obs[[feature]] <- sum(valid)
    fitted <- .fit_frame_ri_feature(
      beta[, feature],
      sampling_variance[, feature],
      X,
      groups,
      fit = fit_mode
    )
    if (is.null(fitted)) next
    fixed <- seq_along(coefficient_names)
    estimate[fixed, feature] <- fitted$coefficient
    std_error[fixed, feature] <- fitted$standard_error
    statistic[fixed, feature] <- fitted$statistic
    p_value[fixed, feature] <- fitted$p_value
    estimate[length(fixed) + 1L, feature] <- fitted$vc_intercept
    estimate[length(fixed) + 2L, feature] <- fitted$vc_resid
    converged[[feature]] <- fitted$converged
    log_likelihood[[feature]] <- fitted$log_likelihood
  }
  list(
    assays = list(
      estimate = estimate,
      std_error = std_error,
      statistic = statistic,
      p_value = p_value
    ),
    observations = rows,
    diagnostics = list(
      converged = converged,
      log_likelihood = log_likelihood,
      n_obs = n_obs
    )
  )
}

.fit_frame_ols_block <- function(arrays, design, options) {
  beta <- arrays$beta
  X <- design$X
  result <- get_reducer("ols:voxelwise")$fun(
    beta, NULL, X, NULL, NULL, NULL, NULL, NULL, options
  )
  coefficient_names <- colnames(X) %||% paste0("X", seq_len(ncol(X)))
  list(
    assays = list(
      estimate = result$coef,
      std_error = result$se_coef,
      statistic = result$t_coef,
      p_value = result$p_coef
    ),
    observations = .frame_fixed_result_rows(coefficient_names),
    diagnostics = list(
      sigma2 = as.numeric(result$sigma2),
      degrees_freedom = as.numeric(result$df_res),
      n_obs = as.integer(result$n_obs)
    )
  )
}

.frame_assay_names <- function(frame) names(fmridataset::assays(frame))

.frame_reducer_digest <- function(reducer) {
  digest::digest(
    list(
      name = reducer$name,
      requires = reducer$requires,
      provides = reducer$provides,
      options_schema = reducer$options_schema,
      input_shape = reducer$input_shape,
      model_contract = reducer$model_contract,
      frame_formals = formals(reducer$frame_fun),
      frame_body = deparse(body(reducer$frame_fun), width.cutoff = 500L)
    ),
    algo = "xxhash64"
  )
}

.frame_plan_assay_fingerprint <- function(frame, name) {
  if (is.null(name)) return(NULL)
  selection <- .frame_fit_selection(frame)
  descriptor <- fmridataset::assay(selection$base, name)
  fmridataset::source_fingerprint(descriptor$source)
}

.validate_frame_reducer_assays <- function(reducer, estimate, variance, frame) {
  required <- setdiff(reducer$requires %||% character(), "X")
  supported <- list(beta = estimate, var = variance)
  unavailable <- required[
    !required %in% names(supported) |
      vapply(required, function(name) is.null(supported[[name]]), logical(1))
  ]
  if (length(unavailable)) {
    stop(
      "Reducer '", reducer$name, "' requires frame inputs: ",
      paste(unavailable, collapse = ", "), ".",
      call. = FALSE
    )
  }
  chosen <- unname(unlist(supported[intersect(required, names(supported))],
    use.names = FALSE
  ))
  missing <- setdiff(chosen, .frame_assay_names(frame))
  if (length(missing)) {
    stop("Frame assay not found: ", paste(missing, collapse = ", "), ".",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Construct a lazy frame-native group-analysis plan
#'
#' `group_plan()` compiles design metadata and resolves stable axis IDs without
#' reading imaging assays. Numerical values are read only by [compute()], in
#' bounded feature blocks, and dispatched through the selected reducer's frame
#' execution contract.
#'
#' @param frame An `fmri_frame` or synchronized view.
#' @param design A `multidesign::design_spec` or compiled design.
#' @param method Registered reducer name with frame execution support.
#' @param estimate Effect-assay name.
#' @param variance Known sampling-variance assay name, or `NULL` for reducers
#'   that do not consume it.
#' @param memory_budget Maximum bytes for input assay blocks.
#' @param block_size Optional explicit feature-block width.
#' @param options Reducer options.
#' @return A serializable `fmri_group_plan`.
#' @examples
#' if (requireNamespace("fmridataset", quietly = TRUE) &&
#'     requireNamespace("multidesign", quietly = TRUE) &&
#'     utils::packageVersion("fmridataset") >= "0.12.0" &&
#'     utils::packageVersion("multidesign") >= "0.2.0") {
#'   obs <- data.frame(
#'     .obs_id = paste0("o", 1:6),
#'     subject = factor(rep(c("s1", "s2", "s3"), each = 2)),
#'     cond = factor(rep(c("a", "b"), 3))
#'   )
#'   sp <- fmridataset::index_space(2L, ids = c("p1", "p2"))
#'   fr <- fmridataset::fmri_frame(
#'     assays = list(
#'       beta = fmridataset::memory_source(matrix(rnorm(12), 6, 2)),
#'       variance = fmridataset::memory_source(matrix(0.2, 6, 2))
#'     ),
#'     observations = obs,
#'     features = fmridataset::feature_axis(
#'       data.frame(.feature_id = fmridataset::feature_ids(sp)),
#'       space = sp
#'     )
#'   )
#'   des <- multidesign::design_spec(fixed = ~ cond, random = ~ 1 | subject)
#'   gp <- group_plan(fr, des, method = "lmm:ri_knownvar")
#'   gp$method
#' }
#' @export
group_plan <- function(
  frame,
  design,
  method = "lmm:ri_knownvar",
  estimate = "beta",
  variance = "variance",
  memory_budget = 256 * 1024^2,
  block_size = NULL,
  options = list()
) {
  .require_frame_deps("group_plan()")
  if (!inherits(frame, c("fmri_frame", "fmri_view"))) {
    stop("`frame` must be an fmri_frame or fmri_view.", call. = FALSE)
  }
  if (!is.list(options)) stop("`options` must be a list.", call. = FALSE)
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !nzchar(method)) {
    stop("`method` must be one non-empty reducer name.", call. = FALSE)
  }
  method <- .normalize_reducer_name(method)
  reducer <- get_reducer(method)
  if (is.null(reducer)) stop("Unknown reducer: ", method, ".", call. = FALSE)
  if (!is.function(reducer$frame_fun)) {
    stop("Reducer '", method, "' does not support fmri_frame execution.",
      call. = FALSE
    )
  }
  if (!"var" %in% (reducer$requires %||% character())) variance <- NULL
  .validate_frame_reducer_assays(reducer, estimate, variance, frame)
  compiled <- if (inherits(design, "design_spec")) {
    multidesign::compile_design(frame, design)
  } else {
    design
  }
  if (!inherits(compiled, "compiled_design")) {
    stop("`design` must be a design_spec or compiled_design.", call. = FALSE)
  }
  frame_ids <- fmridataset::observation_ids(frame)
  observation_index <- match(compiled$observation_ids, frame_ids)
  if (anyNA(observation_index) || anyDuplicated(observation_index)) {
    stop("Compiled design observation IDs do not align uniquely with the frame.",
      call. = FALSE
    )
  }
  X <- multidesign::model_matrix(compiled)
  if (qr(X)$rank < ncol(X)) {
    stop("The fixed-effects design matrix is rank deficient.", call. = FALSE)
  }
  groups <- if (identical(method, "lmm:ri_knownvar")) {
    .frame_random_intercept_only(compiled)
  } else {
    NULL
  }
  if (ncol(frame) < 1L) {
    stop("Frame group plans require at least one feature.", call. = FALSE)
  }
  width <- .frame_fit_block_size(
    nrow(X),
    ncol(frame),
    length(intersect(reducer$requires %||% character(), c("beta", "var"))),
    memory_budget,
    block_size
  )
  structure(
    list(
      frame = frame,
      design = compiled,
      method = method,
      estimate = estimate,
      variance = variance,
      observation_index = as.integer(observation_index),
      observation_ids = compiled$observation_ids,
      feature_ids = fmridataset::feature_ids(frame),
      space_digest = fmridataset::space_digest(fmridataset::space(frame)),
      block_size = width,
      memory_budget = memory_budget,
      options = .validate_registered_reducer_options(reducer, options),
      execution_design = list(X = X, groups = groups),
      estimate_source_fingerprint = .frame_plan_assay_fingerprint(frame, estimate),
      variance_source_fingerprint = .frame_plan_assay_fingerprint(frame, variance),
      reducer_digest = .frame_reducer_digest(reducer),
      schema_version = 1L
    ),
    class = "fmri_group_plan"
  )
}

.combine_frame_block_results <- function(blocks) {
  if (!length(blocks)) stop("Frame group plans require at least one feature.",
    call. = FALSE
  )
  observations <- blocks[[1L]]$observations
  if (!all(vapply(blocks, function(x) identical(x$observations, observations), logical(1)))) {
    stop("Frame reducer returned inconsistent result observation metadata.",
      call. = FALSE
    )
  }
  assay_names <- names(blocks[[1L]]$assays)
  if (!all(vapply(blocks, function(x) identical(names(x$assays), assay_names), logical(1)))) {
    stop("Frame reducer returned inconsistent assay names across blocks.",
      call. = FALSE
    )
  }
  assays <- setNames(lapply(assay_names, function(name) {
    do.call(cbind, lapply(blocks, function(x) x$assays[[name]]))
  }), assay_names)
  diagnostic_names <- unique(unlist(lapply(blocks, function(x) names(x$diagnostics))))
  diagnostics <- setNames(lapply(diagnostic_names, function(name) {
    unlist(lapply(blocks, function(x) x$diagnostics[[name]]), use.names = FALSE)
  }), diagnostic_names)
  list(assays = assays, observations = observations, diagnostics = diagnostics)
}

#' Construct a standardized statistical result frame
#'
#' @param assays Named observation-by-feature result assays.
#' @param observations Result-row metadata containing stable `.obs_id` values.
#' @param features The aligned spatial feature axis.
#' @param method Registered statistical reducer name.
#' @param diagnostics Per-feature diagnostics.
#' @param term_data Compiled term metadata.
#' @param source_observation_ids Stable source observation IDs.
#' @param metadata Additional result metadata.
#' @param provenance Serializable derivation provenance.
#' @return An `fmri_frame` marked with a versioned statistical-result schema.
#' @examples
#' if (requireNamespace("fmridataset", quietly = TRUE) &&
#'     requireNamespace("multidesign", quietly = TRUE) &&
#'     utils::packageVersion("fmridataset") >= "0.12.0" &&
#'     utils::packageVersion("multidesign") >= "0.2.0") {
#'   sp <- fmridataset::index_space(2L, ids = c("p1", "p2"))
#'   ax <- fmridataset::feature_axis(
#'     data.frame(.feature_id = fmridataset::feature_ids(sp)),
#'     space = sp
#'   )
#'   rf <- result_frame(
#'     assays = list(estimate = matrix(c(1, 2), 1, 2)),
#'     observations = data.frame(.obs_id = "intercept"),
#'     features = ax,
#'     method = "ols:voxelwise"
#'   )
#'   inherits(rf, "fmri_frame")
#' }
#' @export
result_frame <- function(assays, observations, features, method,
                         diagnostics = list(), term_data = NULL,
                         source_observation_ids = NULL, metadata = list(),
                         provenance = NULL) {
  .require_frame_deps("result_frame()")
  if (!is.data.frame(observations) || !".obs_id" %in% names(observations) ||
      anyNA(observations$.obs_id) || anyDuplicated(observations$.obs_id)) {
    stop("Result observations require unique, non-missing `.obs_id` values.",
         call. = FALSE)
  }
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !nzchar(method)) {
    stop("`method` must be one non-empty reducer name.", call. = FALSE)
  }
  if (!is.list(diagnostics)) {
    stop("`diagnostics` must be a named list of per-feature values.",
         call. = FALSE)
  }
  # Aligned values (per-feature diagnostics, term rows, source observation
  # IDs) are typed tables: fmridataset rejects them as container metadata.
  tables <- list()
  diagnostic_table <- .result_diagnostic_table(
    diagnostics, .result_feature_ids(features)
  )
  if (!is.null(diagnostic_table)) tables$diagnostics <- diagnostic_table
  if (is.data.frame(term_data) && ncol(term_data)) {
    tables$term_data <- fmridataset::auxiliary_table(
      as.data.frame(term_data), role = "terms"
    )
  }
  if (!is.null(source_observation_ids)) {
    tables$source_observations <- fmridataset::auxiliary_table(
      data.frame(
        .obs_id = as.character(source_observation_ids),
        stringsAsFactors = FALSE
      ),
      key = ".obs_id",
      role = "source_observations"
    )
  }
  metadata <- utils::modifyList(list(
    result_schema_version = 1L,
    result_kind = "statistical",
    method = method
  ), metadata)
  fmridataset::fmri_frame(
    assays = assays,
    observations = observations,
    features = features,
    tables = tables,
    active_assay = if ("estimate" %in% names(assays)) "estimate" else names(assays)[[1L]],
    metadata = metadata,
    provenance = provenance
  )
}

.result_feature_ids <- function(features) {
  if (inherits(features, "axis_frame")) return(fmridataset::axis_ids(features))
  if (inherits(features, "feature_space")) {
    return(fmridataset::feature_ids(features))
  }
  NULL
}

.result_diagnostic_table <- function(diagnostics, feature_ids) {
  if (!length(diagnostics)) return(NULL)
  diagnostic_names <- names(diagnostics)
  if (is.null(diagnostic_names) || anyNA(diagnostic_names) ||
      any(!nzchar(diagnostic_names)) || anyDuplicated(diagnostic_names)) {
    stop("`diagnostics` must be a uniquely named list.", call. = FALSE)
  }
  n <- length(feature_ids)
  if (!n) {
    n <- max(lengths(diagnostics))
    feature_ids <- sprintf("feature-%06d", seq_len(n))
  }
  columns <- lapply(diagnostic_names, function(name) {
    value <- diagnostics[[name]]
    if (is.list(value) || !is.null(dim(value)) ||
        !(length(value) %in% c(1L, n))) {
      stop("Diagnostic '", name, "' must be a scalar or one value per feature.",
           call. = FALSE)
    }
    rep_len(unname(value), n)
  })
  names(columns) <- diagnostic_names
  data <- data.frame(
    .feature_id = as.character(feature_ids),
    stringsAsFactors = FALSE
  )
  data[diagnostic_names] <- columns
  fmridataset::auxiliary_table(data, key = ".feature_id", role = "diagnostics")
}

# Per-feature diagnostics stored on a result frame, as a data frame.
.result_frame_diagnostics <- function(x) {
  if (inherits(x, "fmri_group_fit")) x <- x$result
  tables <- x$tables %||% x$base$tables
  value <- tables$diagnostics
  if (is.null(value)) return(NULL)
  as.data.frame(fmridataset::table_data(value))
}

.compute_group_plan <- function(plan) {
  .require_frame_deps("compute() on an fmri_group_plan")
  if (!inherits(plan, "fmri_group_plan") || !identical(plan$schema_version, 1L)) {
    stop("`plan` must be a valid fmri_group_plan.", call. = FALSE)
  }
  reducer <- get_reducer(plan$method)
  if (is.null(reducer) || !is.function(reducer$frame_fun)) {
    stop("The planned frame reducer is unavailable: ", plan$method, ".",
      call. = FALSE
    )
  }
  current_observation_ids <- fmridataset::observation_ids(plan$frame)
  current_feature_ids <- fmridataset::feature_ids(plan$frame)
  current_space_digest <- fmridataset::space_digest(
    fmridataset::space(plan$frame)
  )
  if (!identical(current_observation_ids[plan$observation_index], plan$observation_ids) ||
      !identical(current_feature_ids, plan$feature_ids) ||
      !identical(current_space_digest, plan$space_digest)) {
    stop("Frame plan axes or spatial identity changed after planning.",
      call. = FALSE
    )
  }
  if (!identical(.frame_reducer_digest(reducer), plan$reducer_digest)) {
    stop("Frame reducer contract changed after planning.", call. = FALSE)
  }
  if (!identical(
    .frame_plan_assay_fingerprint(plan$frame, plan$estimate),
    plan$estimate_source_fingerprint
  ) || !identical(
    .frame_plan_assay_fingerprint(plan$frame, plan$variance),
    plan$variance_source_fingerprint
  )) {
    stop("Frame assay source changed after planning.", call. = FALSE)
  }
  selection <- .frame_fit_selection(plan$frame)
  source_observations <- selection$observations[plan$observation_index]
  estimate_assay <- fmridataset::assay(selection$base, plan$estimate)
  variance_assay <- if (is.null(plan$variance)) NULL else {
    fmridataset::assay(selection$base, plan$variance)
  }
  starts <- seq.int(1L, length(selection$features), by = plan$block_size)
  blocks <- lapply(starts, function(start) {
    local_features <- seq.int(
      start, min(start + plan$block_size - 1L, length(selection$features))
    )
    source_features <- selection$features[local_features]
    arrays <- list(beta = fmridataset::source_read(
      estimate_assay$source,
      observations = source_observations,
      features = source_features
    ))
    if (!is.null(variance_assay)) {
      arrays$var <- fmridataset::source_read(
        variance_assay$source,
        observations = source_observations,
        features = source_features
      )
    }
    reducer$frame_fun(arrays, plan$execution_design, plan$options)
  })
  combined <- .combine_frame_block_results(blocks)
  result <- result_frame(
    assays = combined$assays,
    observations = combined$observations,
    features = fmridataset::feature_axis(plan$frame),
    method = plan$method,
    term_data = multidesign::term_data(plan$design),
    diagnostics = combined$diagnostics,
    source_observation_ids = plan$observation_ids,
    provenance = fmridataset::provenance_graph(
      fmridataset::provenance_record(
        "fmrigds::compute_group_plan",
        inputs = list(
          observation_ids = plan$observation_ids,
          feature_ids = plan$feature_ids,
          estimate_assay = plan$estimate,
          variance_assay = plan$variance
        ),
        parameters = list(
          method = plan$method,
          memory_budget = plan$memory_budget,
          block_size = plan$block_size
        ),
        outputs = list(
          result_observation_ids = combined$observations$.obs_id,
          space_digest = plan$space_digest
        ),
        software = list(package = "fmrigds", version = .pkg_version())
      )
    )
  )
  structure(
    list(
      result = result,
      design = plan$design,
      plan = plan,
      diagnostics = c(
        combined$diagnostics,
        list(block_size = plan$block_size)
      )
    ),
    class = "fmri_group_fit"
  )
}

#' @export
print.fmri_group_plan <- function(x, ...) {
  cat("<fmri_group_plan>", x$method, "\n")
  cat("  observations:", length(x$observation_ids), "\n")
  cat("  features:", length(x$feature_ids), "\n")
  cat("  block size:", x$block_size, "\n")
  invisible(x)
}

#' @export
explain.fmri_group_plan <- function(x, ...) {
  list(
    class = "fmri_group_plan",
    method = x$method,
    observations = length(x$observation_ids),
    features = length(x$feature_ids),
    assays = Filter(Negate(is.null), list(
      estimate = x$estimate,
      variance = x$variance
    )),
    space_digest = x$space_digest,
    block_size = x$block_size,
    memory_budget = x$memory_budget,
    digest = digest_plan(x)
  )
}

#' Fit a registered group reducer over frame feature blocks
#'
#' `fit_group()` is the eager convenience wrapper for [group_plan()] followed
#' by [compute()]. The default known-variance random-intercept model is
#' `diag(sampling_variance) + vc_resid I + vc_intercept Z Z'`; other registered
#' frame kernels may use different input and model contracts.
#'
#' @param frame An `fmri_frame` or synchronized view.
#' @param estimate Name of the effect assay.
#' @param variance Name of the known sampling-variance assay.
#' @param design A `design_spec` or `compiled_design`.
#' @param memory_budget Maximum bytes for the two input feature blocks.
#' @param block_size Optional explicit feature-block width.
#' @param fit Likelihood criterion, `"REML"` or `"ML"`.
#' @param method Registered frame-capable reducer. The default is
#'   `"lmm:ri_knownvar"`; `"ols:voxelwise"` provides unweighted fixed-effects
#'   fitting when no sampling-variance assay is available.
#' @param options Named reducer options.
#' @return An `fmri_group_fit` whose `result` is an `fmri_frame` sharing the
#'   input feature IDs and spatial domain.
#' @examples
#' if (requireNamespace("fmridataset", quietly = TRUE) &&
#'     requireNamespace("multidesign", quietly = TRUE) &&
#'     utils::packageVersion("fmridataset") >= "0.12.0" &&
#'     utils::packageVersion("multidesign") >= "0.2.0") {
#'   obs <- data.frame(
#'     .obs_id = paste0("o", 1:6),
#'     subject = factor(rep(c("s1", "s2", "s3"), each = 2)),
#'     cond = factor(rep(c("a", "b"), 3))
#'   )
#'   sp <- fmridataset::index_space(2L, ids = c("p1", "p2"))
#'   fr <- fmridataset::fmri_frame(
#'     assays = list(
#'       beta = fmridataset::memory_source(matrix(rnorm(12), 6, 2)),
#'       variance = fmridataset::memory_source(matrix(0.2, 6, 2))
#'     ),
#'     observations = obs,
#'     features = fmridataset::feature_axis(
#'       data.frame(.feature_id = fmridataset::feature_ids(sp)),
#'       space = sp
#'     )
#'   )
#'   des <- multidesign::design_spec(fixed = ~ cond, random = ~ 1 | subject)
#'   fit <- fit_group(fr, design = des, method = "lmm:ri_knownvar")
#'   inherits(fit, "fmri_group_fit")
#' }
#' @export
fit_group <- function(
  frame,
  estimate = "beta",
  variance = "variance",
  design,
  memory_budget = 256 * 1024^2,
  block_size = NULL,
  fit = c("REML", "ML"),
  method = "lmm:ri_knownvar",
  options = list()
) {
  .require_frame_deps("fit_group()")
  if (!is.list(options)) stop("`options` must be a list.", call. = FALSE)
  fit <- match.arg(fit)
  normalized_method <- if (is.character(method) && length(method) == 1L &&
      !is.na(method)) .normalize_reducer_name(method) else ""
  if (startsWith(normalized_method, "lmm:") && is.null(options$fit)) {
    options$fit <- fit
  }
  compute(group_plan(
    frame = frame,
    design = design,
    method = method,
    estimate = estimate,
    variance = variance,
    memory_budget = memory_budget,
    block_size = block_size,
    options = options
  ))
}

#' @export
print.fmri_group_fit <- function(x, ...) {
  cat("<fmri_group_fit>", ncol(x$result), "features\n")
  cat("  reducer:", x$plan$method, "\n")
  if (!is.null(x$diagnostics$converged)) {
    cat(
      "  converged:", sum(x$diagnostics$converged), "/",
      length(x$diagnostics$converged), "\n"
    )
  }
  invisible(x)
}
