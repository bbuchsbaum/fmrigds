write_gds_h5 <- function(gds,
                         file,
                         options = list()) {
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("hdf5r package required to write HDF5", call. = FALSE)
  }
  overwrite <- options$overwrite %||% TRUE
  if (!overwrite && file.exists(file)) {
    stop("File exists and overwrite = FALSE: ", file, call. = FALSE)
  }
  .h5_assert_writable_space(gds$space)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  h5 <- hdf5r::H5File$new(file, mode = "w")
  on.exit(h5$close_all(), add = TRUE, after = FALSE)

  g <- h5$create_group("gds")
  on.exit(g$close(), add = TRUE, after = FALSE)
  # Write a small version stamp for validators/readers
  g$create_dataset("version", "gds-h5/0.1")

  axes <- g$create_group("axes")
  on.exit(axes$close(), add = TRUE, after = FALSE)
  axes$create_dataset("subjects", gds$subjects)
  axes$create_dataset("contrasts", gds$contrasts)

  if (!is.null(gds$col_data) && nrow(gds$col_data) && ncol(gds$col_data)) {
    cd <- gds$col_data
    .write_h5_axis_table(axes, "subjects_table", cd[gds$subjects, , drop = FALSE])
  }

  if (!is.null(gds$row_data) && nrow(gds$row_data) && ncol(gds$row_data)) {
    # The constructor aligns row_data to the assay axis. Display labels
    # such as ROI numbers must never trigger a second join here.
    .write_h5_axis_table(axes, "samples_table", gds$row_data)
  }

  kdata <- contrast_data(gds)
  if (!is.null(kdata) && nrow(kdata) && ncol(kdata)) {
    .write_h5_axis_table(axes, "contrasts_table", kdata[gds$contrasts, , drop = FALSE])
  }

  space_group <- g$create_group("space")
  on.exit(space_group$close(), add = TRUE, after = FALSE)
  space_group$create_attr("type", gds$space$type)
  if (inherits(gds$space, "space_voxel")) {
    voxel_group <- space_group$create_group("voxel")
    on.exit(voxel_group$close(), add = TRUE, after = FALSE)
    voxel_group$create_dataset("dim", gds$space$dim)
    voxel_group$create_dataset("affine", gds$space$affine)
    has_mask_idx <- !is.null(gds$space$mask_idx)
    if (has_mask_idx) {
      voxel_group$create_dataset("mask_idx", gds$space$mask_idx)
    }
    storage <- gds$space$storage %||% if (has_mask_idx) "packed" else "dense"
    if (!has_mask_idx) storage <- "dense"
    voxel_group$create_dataset("storage", as.character(storage)[1L])
  }
  if (inherits(gds$space, "space_parcels")) {
    parcel_group <- space_group$create_group("parcels")
    on.exit(parcel_group$close(), add = TRUE, after = FALSE)
    parcel_group$create_dataset("labels", gds$space$labels)
  }
  if (inherits(gds$space, "space_sample_labels")) {
    sl_group <- space_group$create_group("sample_labels")
    on.exit(sl_group$close(), add = TRUE, after = FALSE)
    sl_labels <- gds$space$labels %||% seq_len(dim(assays(gds)[[1]])[1])
    sl_group$create_dataset("labels", sl_labels)
  }

  assays_group <- g$create_group("assays")
  on.exit(assays_group$close(), add = TRUE, after = FALSE)
  dims <- dim(assays(gds)[[1]])
  chunk <- c(min(1024L, dims[1L]), min(32L, dims[2L]), min(8L, dims[3L]))
  for (name in names(assays(gds))) {
    ds <- assays_group$create_dataset(name, assays(gds)[[name]], chunk_dims = chunk)
    ds$close()
  }

  metadata_group <- g$create_group("metadata")
  on.exit(metadata_group$close(), add = TRUE, after = FALSE)
  metadata <- gds$metadata
  if (isTRUE(attr(gds$assays[["var"]], "synthetic_unit_variance"))) metadata$synthetic_var <- TRUE
  meta_json <- jsonlite::toJSON(.serialize_metadata(metadata), auto_unbox = TRUE, null = "null")
  metadata_group$create_dataset("json", meta_json)
  metadata_group$create_dataset("synthetic_var", as.integer(isTRUE(metadata$synthetic_var)))

  prov_group <- g$create_group("provenance")
  on.exit(prov_group$close(), add = TRUE, after = FALSE)
  log_entries <- as.character(gds$metadata$provenance$log %||% character())
  .h5_create_character_dataset(prov_group, "log", log_entries)

  families <- gds$metadata$map_families %||% list()
  if (length(families)) {
    align_group <- g$create_group("alignments")
    on.exit(align_group$close(), add = TRUE, after = FALSE)
    for (nm in names(families)) {
      fam_group <- align_group$create_group(nm)
      fam_json <- tryCatch(
        jsonlite::toJSON(.serialize_map_families(stats::setNames(list(families[[nm]]), nm))[[1L]],
                         auto_unbox = TRUE, digits = NA, null = "null"),
        error = function(e) NULL
      )
      if (!is.null(fam_json)) {
        fam_group$create_dataset("json", as.character(fam_json))
      } else {
        serialized <- .serialize_map_family_lines(families[[nm]])
        fam_group$create_dataset("serialized", serialized)
      }
      fam_group$close()
    }
  }
}

# The native HDF5 schema can only describe voxel, parcel and sample-label
# spaces. Writing any other space type (surface, basis, ...) would produce a
# file whose /gds/space group carries a type attribute but no data, which the
# reader then refuses. Fail early, before the file is created.
.h5_assert_writable_space <- function(space) {
  ok <- inherits(space, "space_voxel") ||
    inherits(space, "space_parcels") ||
    inherits(space, "space_sample_labels")
  if (!ok) {
    type <- space$type %||% paste(class(space), collapse = "/")
    stop(
      "write_gds_h5() cannot serialise a '", type, "' space: the native HDF5 ",
      "layout only supports voxel, parcels and sample_labels spaces. ",
      "Map the data to a supported space before writing.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.serialize_metadata <- function(meta) {
  if (inherits(meta, "numeric_version")) return(as.character(meta))
  if (is.list(meta)) return(lapply(meta, .serialize_metadata))
  meta
}

.serialize_map_family_lines <- function(family) {
  out <- character()
  con <- textConnection("out", "w", local = TRUE)
  serialize(family, con, ascii = TRUE)
  close(con)
  out
}

.prepare_col_data_column <- function(x) {
  if (is.factor(x)) {
    return(list(data = as.character(x), type = "character"))
  }
  if (is.logical(x)) {
    return(list(data = as.integer(x), type = "logical"))
  }
  if (is.integer(x)) {
    return(list(data = as.integer(x), type = "integer"))
  }
  if (is.numeric(x)) {
    return(list(data = as.numeric(x), type = "numeric"))
  }
  if (is.character(x)) {
    return(list(data = x, type = "character"))
  }
  # Fallback: coerce to character
  list(data = as.character(x), type = "character")
}

.write_h5_axis_table <- function(parent_group, group_name, df) {
  tbl <- parent_group$create_group(group_name)
  on.exit(tbl$close())
  schema <- lapply(colnames(df), function(nm) {
    x <- df[[nm]]
    if (is.factor(x)) {
      # Integer codes preserve missing observations. Keep levels (including
      # unused ones) and any explicit contrast matrix independent of locale.
      ct <- attr(x, "contrasts", exact = TRUE)
      spec <- list(levels = levels(x), ordered = is.ordered(x),
                   contrasts = ct, columns = colnames(ct))
      ds <- tbl$create_dataset(nm, as.integer(x))
      ds$close()
      return(list(name = nm, type = "factor", spec = as.character(
        jsonlite::toJSON(spec, digits = NA, null = "null"))))
    }
    prepared <- .prepare_col_data_column(x)
    ds <- tbl$create_dataset(nm, prepared$data)
    ds$close()
    list(name = nm, type = prepared$type)
  })
  schema_json <- jsonlite::toJSON(schema, auto_unbox = TRUE, null = "null")
  tbl$create_dataset("schema", schema_json)
  invisible(NULL)
}
