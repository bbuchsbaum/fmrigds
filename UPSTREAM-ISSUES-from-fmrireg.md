# fmrigds issues surfaced by fmrireg integration

Three issues found while stabilizing fmrireg's test suite (2026-06-18). All
reproduced directly against fmrigds `0.1.0.9000`. **None are regressions**, but
all three are reachable from fmrireg: the active `fmrireg::group_data()`
(`R/group_data_gds.R:12`, which shadows the legacy `R/group_data.R:43`) routes
`format="h5"/"nifti"/...` to `fmrigds::gds()`. Priority order below: **3b → 3a → 3c**.

---

## 3b — NIfTI adapter ignores `subjects=` and pairs beta/se by a trailing-token basename heuristic (MEDIUM)

**Verdict:** real. The only one with correctness teeth.

**Symptom:** `gds(list(beta=..., se=...), format="nifti", subjects=...)` errors with
`NIfTI beta and se files must refer to the same subjects` when the stat token is a
*prefix* (e.g. `beta_s01.nii`, `se_s01.nii`), and silently ignores an explicit
`subjects=` vector even when supplied.

**Reproduce:**
```r
fmrigds:::.nifti_subject_key(c("beta_s01.nii","beta_s02.nii"))  #> "beta_s01" "beta_s02"
fmrigds:::.nifti_subject_key(c("se_s01.nii","se_s02.nii"))      #> "se_s01"   "se_s02"
gds(list(beta=bp, se=sp), format="nifti", subjects=c("sub-1","sub-2","sub-3"))
#> Error: NIfTI beta and se files must refer to the same subjects
# With suffix names it "works" but still ignores subjects=:
compute(gds(list(beta=bp2, se=sp2), format="nifti", subjects=c("sub-1","sub-2","sub-3")))$subjects
#> "s01" "s02" "s03"   (NOT sub-1..3)
```

**Root cause:** `R/adapter-nifti.R:147` — `.nifti_probe()` always sets
`subjects <- .nifti_subject_key(files1)` and never reads a `subjects` argument
forwarded through `...`. Pairing is done by `.nifti_align_file_sets()`
(`R/adapter-nifti.R:225-227`), which compares keys produced by
`.nifti_subject_key()` (`R/adapter-nifti.R:198-208`), a regex that strips only a
*trailing* stat token `([_.-](beta|cope|effect|se|stderr|...))+$`.

**Suggested fix:** honor an explicit `subjects=` in `.nifti_probe()`: when
provided and `length(subjects) == length(files1)`, use it directly and pair
beta/se positionally, bypassing the filename heuristic (keep the heuristic only
as the fallback). Mirrors the explicit `subject=` already accepted by
`gds_from_scalar_maps()`.

**fmrireg impact:** `fmrireg::group_data(data=list(beta=, se=), format="nifti", subjects=)`
→ `fmrigds::gds(...)` → this error (confirmed via traceback). fmrireg currently
works around it by naming fixtures `s01_beta.nii`.

---

## 3a — H5 adapter throws an opaque hdf5r assertion on a vector source instead of a clear "single-file only" error (LOW–MED)

**Verdict:** real as an error-message/guard bug (the H5 adapter is single-native-file
by contract; a vector of per-subject files is out of contract — but the failure
mode is unactionable).

**Symptom:** `gds(c("a.h5","b.h5","c.h5"), format="h5")` →
`Error: length(name) == 1 is not TRUE` (from `hdf5r::H5File$open`), with no hint
that the adapter expects a single native fmrigds `.h5` file.

**Root cause:** `R/adapter-h5.R:24-26` — `.h5_open()` forwards the whole `source`
vector to `hdf5r::H5File$new()`. `.h5_detect()` (`R/adapter-h5.R:13`) already
encodes the scalar contract (`length(source) != 1L → FALSE`), but explicit
`format="h5"` bypasses detection and calls `open` on the raw vector.

**Suggested fix:** add a scalar guard at the top of `.h5_open()`:
```r
if (!is.character(source) || length(source) != 1L)
  stop("The HDF5 adapter accepts a single native fmrigds .h5/.hdf5 file ",
       "(one file = one GDS), not a vector of per-subject files. To combine ",
       "per-subject maps use nifti_source()/as_gds(), or write a single GDS first.",
       call. = FALSE)
```

**fmrireg impact:** `fmrireg::group_data(<vector of .h5>, format="h5")` can reach
this; fmrireg's h5-parity test currently `try()`s it and falls back to `as_gds()`.

---

## 3c — `as_gds()` / NIfTI gds path stamp synthetic `"1".."N"` sample labels where unlabeled (LOW, cosmetic)

**Verdict:** real; values unaffected, but the synthetic labels are persisted as
`row_data$sample` (genuine metadata, not only dimnames).

**Reproduce:**
```r
g <- as_gds(list(beta=beta, se=se), space=NULL, subjects=paste0("sub-",1:3))
sample_labels(g)   #> "1" "2" ... ; row_data(g)$sample is "1".."N"
```

**Root cause:** `R/interop.R:46` (and `R/adapter-memory.R:60`) —
`sample_labels <- dn[[1L]] %||% as.character(seq_len(dims[1L]))`; for the NIfTI
path, `.sample_labels_from_row_data()` (`R/gds-class.R:454-470`) falls through to
`as.character(space$mask_idx)`.

**Suggested fix:** when no real labels exist, leave sample labels NULL rather than
stamping positional `"1".."N"` (requires a NULL-tolerant sample space, or have
`sample_labels()` treat purely-positional labels as absent).

**fmrireg impact:** surfaces as differing `rownames` on `fmri_meta()` coefficients
vs the legacy path; fmrireg parity tests compare with `unname()`.

---

### Note for fmrireg maintainers (not an fmrigds issue)

`fmrireg` defines `group_data()` twice: `R/group_data.R:43` (legacy switch to
`group_data_from_*`) is shadowed at load time by `R/group_data_gds.R:12` (routes
to `fmrigds::gds`). The legacy version is effectively dead code; worth removing or
reconciling to avoid confusion about which path runs.
