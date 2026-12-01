# Reducer options validation utilities (internal)

#' Validate reducer options against schema
#' @keywords internal
validate_reducer_options <- function(schema, opts, allow_unknown = FALSE,
                                     scalar_enums = FALSE) {
  opts <- opts %||% list()
  if (!is.list(opts)) {
    stop("Reducer options must be a list.", call. = FALSE)
  }
  if (length(opts) && (is.null(names(opts)) || anyNA(names(opts)) ||
                       any(!nzchar(names(opts))) || anyDuplicated(names(opts)))) {
    stop("Reducer options must be a named list with unique option names.", call. = FALSE)
  }
  schema <- schema %||% list()
  if (!is.list(schema)) {
    stop("Reducer options_schema must be a list.", call. = FALSE)
  }

  if (!isTRUE(allow_unknown)) {
    supports_custom_weights <- is.character(schema[["weights"]]) &&
      "custom" %in% schema[["weights"]]
    # `use_weight()`'s documented custom scheme carries its numeric payload in
    # this companion option; the reducer's `weights` declaration authorizes it.
    supported <- c(names(schema), if (supports_custom_weights) "custom_weights")
    unknown <- setdiff(names(opts), supported)
    if (length(unknown)) {
      stop(
        "Unknown reducer option(s): ",
        paste(sprintf("'%s'", unknown), collapse = ", "),
        ". Supported options are declared by the reducer schema",
        if (length(supported)) paste0(" (", paste(sprintf("'%s'", supported), collapse = ", "), ")") else "",
        ". To accept custom options, register the reducer with allow_unknown_options = TRUE.",
        call. = FALSE
      )
    }
  }

  for (nm in names(schema)) {
    allowed <- schema[[nm]]
    # enum-like schema: character vector of allowed values
    if (is.character(allowed)) {
      if (is.null(opts[[nm]])) {
        # default to first allowed value
        opts[[nm]] <- allowed[[1L]]
      } else if (!length(opts[[nm]]) ||
                 (isTRUE(scalar_enums) && length(opts[[nm]]) != 1L) ||
                 !isTRUE(all(opts[[nm]] %in% allowed))) {
        stop(sprintf("Invalid option '%s' value '%s'. Allowed: %s. How to fix: choose one of the allowed values.",
                     nm, paste(as.character(opts[[nm]]), collapse = ", "),
                     paste(allowed, collapse = ", ")), call. = FALSE)
      } else if (isTRUE(scalar_enums)) {
        # Kernels dispatch on the plain string, even for a factor or named value.
        opts[[nm]] <- allowed[[match(opts[[nm]], allowed)]]
      }
    }
  }
  opts
}

.validate_registered_reducer_options <- function(reducer, opts) {
  validate_reducer_options(
    reducer$options_schema %||% list(),
    opts,
    allow_unknown = isTRUE(reducer$allow_unknown_options),
    # Built-in reducers use character schemas for one choice at a time.
    # Custom reducers retain the historical ability to consume a vector whose
    # elements each belong to their declared enum.
    scalar_enums = reducer$name %in% c(
      "meta:fe", "meta:re", "meta:fe_reg", "meta:re_reg",
      "combine:stouffer", "combine:fisher", "combine:lancaster",
      "perm:onesample", "perm:twosample", "ttest:welch", "ols:voxelwise",
      "lmm:ri", "lmm:ri_slope1", "lmm:ri_knownvar", "lmm:ri_slope1_knownvar"
    )
  )
}

