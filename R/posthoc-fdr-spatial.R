# Spatial FDR (group-wise) ---------------------------------------------------

# Implements a simple spatial FDR by aggregating p-values within spatial
# groups (e.g., parcels/clusters) using Simes' method, then applying a
# weighted BH procedure across groups with weights proportional to group size
# (normalized to mean 1). The resulting group-level q-values are broadcast
# back to samples.

.posthoc_spatial_fdr <- function() {
  function(arrays, opts) {
    sources <- .fdr_p_sources(arrays, opts)
    dims <- dim(sources[[1L]])

    group <- opts$group %||% .resolve_spatial_fdr_group(opts$row_data %||% NULL)
    if (is.null(group)) {
      n <- dims[1L]
      stop(
        "Spatial FDR needs a discrete spatial grouping: one parcel/cluster id per sample.\n",
        "  This object carries none (a bare voxelwise GDS has only dim/affine/mask, ",
        "no parcellation).\n",
        "  Supply a grouping one of two ways:\n",
        sprintf("    1. options = list(group = <length-%d vector of parcel/cluster ids>)\n", n),
        "       e.g. posthoc(g, \"fdr:spatial\", options = list(group = atlas_ids))\n",
        "    2. attach a recognised column before posthoc() (one of: ",
        "feature_group, spatial_group, group, parcel, parcel_id):\n",
        "       g <- with_row_data(g, data.frame(parcel = atlas_ids))\n",
        "  For per-test correction without a parcellation, use fdr:bh or fdr:by instead.",
        call. = FALSE
      )
    }
    if (length(group) != dims[1L]) {
      stop(sprintf(
        "length(options$group) (%d) must equal the sample dimension (%d).",
        length(group), dims[1L]
      ), call. = FALSE)
    }
    # Normalize group IDs to consecutive integers; drop unused levels and preserve NA groups
    gfac <- droplevels(suppressWarnings(as.factor(group)))
    glevels <- levels(gfac)
    gid <- as.integer(gfac)
    n_groups <- length(glevels)
    # Group sizes (exclude NA)
    valid_gid <- !is.na(gid)
    sizes <- tabulate(gid[valid_gid], nbins = n_groups)

    # Helper: Simes aggregation for a vector of p-values in a group
    simes <- function(pv) {
      pv <- pv[is.finite(pv)]
      m <- length(pv)
      if (m == 0) return(NA_real_)
      o <- order(pv)
      ranks <- seq_len(m)
      min(pv[o] * m / ranks)
    }

    # Weighted BH adjusted p-values for group-level p's.
    # Normalize weights to mean 1 over the m actually tested (finite p_g) groups
    # and scale by m, so unused factor levels and all-NA groups never inflate q.
    wbh_adjust <- function(p_g, size_g) {
      ok <- is.finite(p_g) & is.finite(size_g) & (size_g > 0)
      if (!any(ok)) return(rep(NA_real_, length(p_g)))
      idx <- which(ok)
      m <- length(idx)
      w_ok <- size_g[idx] / mean(size_g[idx])
      ord <- order(p_g[idx] / w_ok)
      p_sorted <- p_g[idx][ord]
      w_sorted <- w_ok[ord]
      # compute adjusted values on the sorted scale
      adj_sorted <- (m * (p_sorted / w_sorted)) / seq_len(m)
      # enforce monotonicity and cap at 1
      adj_sorted <- rev(cummin(rev(adj_sorted)))
      adj_sorted <- pmin(adj_sorted, 1)
      outv <- rep(NA_real_, length(p_g))
      outv[idx[ord]] <- adj_sorted
      outv
    }

    # Precompute group membership once (split() instead of repeated which()).
    members_by_group <- split(which(valid_gid), factor(gid[valid_gid], levels = seq_len(n_groups)))

    out_list <- vector("list", length(sources))
    names(out_list) <- names(sources)
    for (out_name in names(sources)) {
      p <- sources[[out_name]]
      out <- array(NA_real_, dim = dims)
      for (j in seq_len(dims[2L])) {
        for (k in seq_len(dims[3L])) {
          pv <- p[, j, k]
          # Aggregate to group-level p-values with Simes
          p_g <- vapply(members_by_group, function(m) {
            if (!length(m)) NA_real_ else simes(pv[m])
          }, numeric(1), USE.NAMES = FALSE)
          # Weighted BH across groups
          q_g <- wbh_adjust(p_g, sizes)
          # Broadcast back to samples within each group
          qv <- rep(NA_real_, length(pv))
          qv[valid_gid] <- q_g[gid[valid_gid]]
          out[, j, k] <- qv
        }
      }
      out_list[[out_name]] <- out
    }

    out_list
  }
}

.resolve_spatial_fdr_group <- function(row_data) {
  .sample_groups_from_row_data(row_data)
}
