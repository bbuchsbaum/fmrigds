# fmrigds (development version)

- Spatial maps and alignments use only nonzero coefficients, including for
  missing input effects and variances. Sparse operators retain sparse storage
  during execution (#36, #44).
- Covariance-aware mapping omits df and tail probabilities by default.
  Supply `df_rule = "shared"` when contributing estimates share a model
  variance scale and residual df. Both mapping and alignment now reject
  unsupported uncertainty modes on effect and variance inputs (#43, #45).
- Reducers validate option names against the selected method (#46).
  The summary random-effects reducer adds REML and Hartung–Knapp inference,
  with an optional lower bound of one on the Hartung–Knapp variance scale.
  DL estimation and Wald inference remain the defaults (#47).

- `perm:onesample` gains whole-brain spatial inference from subject-level
  sign flips: `options = list(spatial = c("tfce", "cluster"))` on a voxel
  space adds TFCE and cluster-mass (or extent) family-wise p-values. One sign
  matrix drives the max-T, max-TFCE and largest-cluster nulls in a single
  compiled, OpenMP-parallel pass over the permutations; the observed flip is
  never in the null and p = (1 + #{null >= obs}) / (1 + n_null). All three
  respect `alternative` (two-sided takes each permutation's maximum over both
  tails). New assays: `z_g`, `n_eff`, `tfce` (signed like `t_g`),
  `p_tfce_fwer`, `cluster_id`, `p_cluster_fwer`; the attachment
  `reduce/perm:onesample/contrast=<c>` holds the null maxima and a cluster
  table (size, mass, FWER p by mass and by extent, peak statistic and peak
  grid/world coordinates). Options: `spatial_stat` (`"z"` default, or `"t"`),
  `tfce_H`/`tfce_E`/`tfce_dh`, `cluster_p` or `cluster_threshold`,
  `cluster_stat`, `connectivity` (6/18/26), `threads`. Voxels with fewer than
  `min_subjects` finite subjects are excluded from the mask. TFCE and
  clusters equal `neurothresh::tfce_fwer()` / `neurothresh::label_clusters()`
  given the same sign flips; the compiled core is vendored from neurothresh
  (`src/nt_spatial_core.h`), so neurothresh stays optional. On a
  243,515-voxel mask with 35 subjects, 5,000 two-sided flips with max-T, TFCE
  and cluster mass take about one minute on eight threads. See
  `vignette("whole-brain-permutation")`.
- `perm:onesample` refuses an explicit `weights = "1/var"` (as it already
  refused `"n_eff"` and `"custom"`): it is unweighted, so the request would
  have been silently ignored (#21). Omitting `weights` or `weights = "equal"`
  is unchanged. The same applies to the other unweighted reducers
  (`ols:voxelwise`, `perm:twosample`, `ttest:welch`). The CLI now forwards
  `--weights` only when it is given.
- Regression tests pin the directional max-statistic FWER of
  `perm:onesample` (#22): `p_fwer >= p_perm` for every `alternative`, with and
  without spatial statistics. The reproducer in #22 no longer fails on the
  current code.
- `register_reducer()` gains `optional_provides` (outputs that become assays
  only when the kernel returns them) and `uses_space` (the engine passes the
  realised sample space as `opts$space`). Kernels may return an `attachment`
  list, stored under `reduce/<reducer>/contrast=<label>`.

- The NIfTI adapter reads t-statistic maps: `gds(list(t = files, df = df),
  format = "nifti")` (or `nifti_source(t = , df = )`) gives the assays `t` and
  `df` for the `combine:*` reducers. `df` is one value or one per subject and
  is constant over voxels; t maps cannot be mixed with beta/se/var maps.

- `ols:voxelwise` fits every sample with all subjects finite in one matrix
  step instead of one sample at a time (about 4x faster on 100,000 samples);
  only samples with missing subjects are refitted individually. Results are
  unchanged.

- The OpenMP thread count now falls back to `OMP_NUM_THREADS` (first value)
  when neither `options(fmrigds.threads)` nor `FMRIGDS_THREADS` is set, so
  `OMP_NUM_THREADS=1` keeps the package single-threaded. Forked workflows
  (`parallel::mclapply()`) should configure one thread before the first
  kernel call (#32).

- `reduce()` forwards the `weights` scheme to reducers that declare
  `options_schema$weights` even when `options` holds another option whose name
  starts with `weights` (e.g. `weights_custom`): `options$weights` partially
  matched it, so the requested scheme was silently not forwarded. Option reads
  now use exact matching. The Stouffer kernel's `opts$weights` had the same
  problem.

# fmrigds 0.1.0

## Group statistics for front ends

- Reducers that declare `"cov_tri"` in `provides` (e.g. `ols:voxelwise`) no
  longer create a bogus `cov_tri` base assay (the packed covariance matrix
  flattened and truncated to the sample count, or all `NA` when covariance
  was not requested). Only the per-pair `cov:<a>:<b>` assays and the
  [coef_cov_tri()] attachment are produced. Attachments now record their
  contrast label, and `compute()` drops covariance attachments carried over
  from an earlier reduce when the plan subsets samples or contrasts.
- New `coef_contrast(x, C, stat, df, alternative, joint, name)` computes
  per-feature linear contrasts of `coef:<term>` assays from a realised
  regression-type result (`ols:voxelwise`, `meta:*_reg`, `lmm:*`): estimate,
  SE (from the `cov:<a>:<b>` assays, which follow any subsetting of the
  result; the packed covariance attachment is used only to resolve keys made
  ambiguous by interaction terms, and only while it still matches the
  samples and contrasts), t with df
  (`df_coef:<term>`, `df_res` or `df`) or z, and p, as
  `contrast:`/`se_contrast:`/`t_contrast:`/`df_contrast:`/`z_contrast:`/
  `p_contrast:<name>` assays. `joint = TRUE` gives one F (or chi-square) test
  for all rows of `C`. Checked against `lm()`, `vcov()` and `anova()`.
- FDR post-hocs given `options$source = "p_<family>:<name>"` now write
  `q_<family>:<name>` (e.g. `q_contrast:<name>`) instead of a bare `q`.
- New parametric `ttest:welch` reducer: per-feature two-sample Welch t test
  (group from `formula = ~ group` or `options$group`) with Welch-Satterthwaite
  df, identical to `stats::t.test(var.equal = FALSE)`; outputs `beta_g`,
  `var_g`, `se_g`, `t_g`, `df`, `z_g`, `p_g`, `n0`, `n1`.
- New `fdr:sabha` post-hoc and exported `spatial_fdr_sabha(z, p, group, alpha,
  tau, lambda, neighbors, min_pi0, empirical_null)`: voxel-level
  structure-adaptive weighted BH with groupwise Storey pi0 weights, optional
  neighbour smoothing, and Efron's central-matching empirical null, with
  groups numbered by sorted label / factor level. Ported from
  `fmrireg::spatial_fdr()` (R and C++) and tested to reproduce its results
  exactly, except that a group's Storey size counts only tests with a finite
  p-value (the original counted missing tests, lowering pi0 and making
  q-values anti-conservative in groups with missing tests). Vector or matrix (column-wise) input. The parcel-level Simes
  method `fdr:spatial` is unchanged.
- `register_reducer()` gains `extra_inputs`: contrastwise reducers can declare
  additional per-feature assays (e.g. a voxelwise covariate) that the engine
  slices per contrast and block exactly like `beta` and passes as
  `opts$inputs`; a missing assay is an error. Regression reducers without a
  design matrix take term names from the row names of their `coef` matrix.
- Documented the tiny-variance policy of the inverse-variance reducers
  (`meta:fe`, `meta:re`, `meta:fe_reg`, `meta:re_reg`; `?reduce`, "Variance
  floor"): subjects with non-finite or non-positive variance are excluded per
  sample, and positive variances are floored at `eps = 1e-12`
  (`options$eps`). Behaviour is unchanged and now pinned by tests.

## CRAN readiness

- `Rcpp` is now imported. Previously compiled reducers failed in a fresh
  session ("enterRNGScope not provided by package 'Rcpp'") and then aborted R.
- `fmridataset` and `multidesign` moved from Imports to Suggests (they are not
  on CRAN); frame workflows check for them and fail informatively.
- OpenMP kernels default to at most two threads (`options(fmrigds.threads)`,
  `FMRIGDS_THREADS`, capped by `OMP_THREAD_LIMIT`).
- The exported API was trimmed: plan-construction internals (`op_*`,
  `add_op`, `gds_plan`, `digest_plan`, provenance helpers), the `*_eager`
  wrappers, and the `plan()` and `space_voxels()` aliases are no longer
  exported. `contrasts()` gains a default method delegating to
  `stats::contrasts()`.
- All examples are runnable (no `\dontrun{}`).

## Statistical fixes

- Permutation FWER now honours one-sided `alternative`; two-sample
  permutation tests always use the observed labelling, and both tests share
  the `(1 + #null >= obs) / (1 + n_null)` convention.
- `ols:voxelwise` returns `NA` where fewer than `p + 1` subjects remain instead
  of reporting inference on zero residual degrees of freedom.
- z-scores derived from t, p, Lancaster and Fisher combinations are computed
  on the log scale and stay finite in the far tail.
- LMM reducers report per-coefficient containment degrees of freedom
  (`df_coef:*`): between-subject coefficients use `N - rank(X_between)`.
- `lmm:ri`/`lmm:ri_slope1` report real convergence; known-variance LMMs mark
  non-positive-variance samples `NA` instead of aborting the run.
- Covariance-provider variance propagation scales by each subject's variance.
- `meta:fe_reg` honours `min_subjects`.

## Plan engine fixes

- `map_to()` and `align()` drop assays they do not propagate and re-derive
  `se`/`t`/`z`/`p`, so downstream FDR no longer uses stale p-values.
- Unknown reducer names and unsupported `weights` schemes now error instead of
  silently running a different analysis.
- `preview()` and `compute(block =)` subset the space and row data to the
  block; `subset()` works on realised GDS objects, sources and dense voxel
  spaces; plan `subjects()`/`contrasts()` reflect subset and reduce steps.
- `save_plan()`/`load_plan()` round-trip vectors and map operators, verify the
  stored digest, and refuse unserialisable custom functions.

## I/O fixes

- HDF5 stores no longer transpose the affine on read and round-trip dense
  voxel spaces and empty provenance logs.
- Native `.h5` stores auto-detect as the `h5` adapter; adapter handles are
  closed when probing fails.
- Image catalogs use catalog subjects, pair uncertainty files by subject,
  support `var`, and expand `**` recursively.
- Factor covariates survive tidy/CSV export; NIfTI and NeuroVol inputs are
  checked for consistent grids and unique subjects; NeuroVol inputs flag
  synthetic unit variance.
- CLI subset values are treated as labels (use `axis=idx:` for positions) and
  leading-zero IDs are preserved.

## Group examination fixes

- `as_fmri_frame()` regenerates stale projection metadata after reduce,
  subset or reordering, and frame results comply with the current
  `fmridataset` metadata contract.
- Deletion sensitivity keeps the multiple-testing family fixed;
  `stability_replicates = 0` no longer crashes; `exact_refit_n` is honoured;
  split stability and `balance_contrasts` are corrected; FE diagnostics use
  the reducer's eligibility rules; report covariates show factor labels.

## Earlier development changes

## Experimental cancellation and spatial dispersion

- Added `experimental_cancellation()` for two complementary diagnostics from a
  single cohort of subject-level voxel maps. Both outputs use one `beta` plus
  genuine `var` or `se` map per subject; within-subject split halves are not
  required.
- `cancellation_probability` estimates voxelwise sign cancellation under a
  random-effects model: meaningful positive and negative effects must both be
  sufficiently prevalent while the population mean remains practically zero.
- `shift_rescue_fraction` measures between-subject localisation variability in
  a local region. It reports the mean fraction of leave-one-subject-out pattern
  mismatch removed by accepted small translations, with variance weighting,
  signal-mass retention, positive signed-correlation, and gain gates.
- Spatial support is selected independently of sign cancellation, allowing a
  same-signed activation that moves locally across subjects to receive a rescue
  estimate even when `cancellation_probability` is low. Automatic support uses
  a high-confidence subject-level meaningful-effect gate before counting local
  prevalence, rather than maximizing soft probabilities across a search
  neighborhood. Spatial rescue remains an experimental descriptive diagnostic
  rather than corrected whole-brain inference.

## Documentation

- Standardized every vignette and pkgdown article on the red `interaction`
  Albers theme, restored theme activation in the fmristore article, and added
  a post-build check that prevents article theme drift.

## Frame-native analysis

- Added `fit_group()` for bounded feature-block fitting directly from aligned
  `fmridataset` estimate and sampling-variance assays.
- Added serializable, metadata-only `group_plan()` objects and reducer-registry
  frame kernels. Random-intercept known-variance and voxelwise OLS reducers now
  share one bounded frame execution path, including explicit observation-ID
  mapping after design-row omission and featurewise missing-data handling.
- Standardized statistical outputs as versioned result `fmri_frame` objects
  and added strict, reversible compatibility projections between complete
  rectangular frames and the legacy feature by subject by contrast GDS cube.
  Ragged or duplicate observation grids are rejected before assay reads.
- The walking-skeleton model supports ragged random-intercept designs,
  preserves feature IDs and spatial identity in a result `fmri_frame`, and is
  numerically checked against `metafor::rma.mv()`.

## Model-conditioned group examination

- Added `examine_group()` as a terminal branch from subject-level plans. It
  reports data validity, cross-fitted model surprise, deletion influence on
  named estimands, and model-adjusted residual geometry without changing the
  source analysis.
- Added exact fixed-effect, meta-regression, and voxelwise OLS diagnostics,
  plus fixed-`tau2` random-effects screening and exact retained-subject refits.
- Added deterministic block scanning and staging, action-plane and drill-down
  plots, selected post-hoc sensitivity analyses, and self-contained HTML reports.
- Corrected the DerSimonian-Laird meta-regression denominator to use
  `tr(W - W X (X' W X)^-1 X' W)` and aligned R/C++ variance-validity rules.
- Hardened CI and pkgdown provisioning for the GitHub-only `neuroim2`,
  `neurotabs`, and `neurothresh` development dependencies.

## Bug fixes (reported issues #1, #5, #6, #7)
- `write_nifti_assays()` and `write_out(format = "nifti")` now preserve the
  input spatial affine (spacing, origin, orientation) and write `scl_slope = 1`
  for 3D outputs, instead of emitting an identity NeuroSpace. Exported group
  maps are now geometrically correct without a manual re-stamp (#6).
- `ols:voxelwise` (and therefore `one_sample()`/`group_ols()`) now applies
  per-sample listwise deletion for non-finite subjects: a single `NaN` subject
  no longer poisons a voxel and an all-`NaN` subject no longer poisons the whole
  map. Samples with too few finite observations are returned as `NA`, a new
  `n_obs` assay reports the effective sample size, and a summary warning is
  emitted when any sample is reduced (#7).
- `one_sample()` / `group_ols(~ 1)` now build the intercept-only design
  automatically and no longer require `col_data` (#1).
- Variance-weighted reducers (`fixed`/`random`/`meta:*`, or any `weights =
  "1/var"` reduction) now error with an actionable message when applied to a
  beta-only GDS whose `var` assay is the synthetic unit-variance placeholder,
  rather than silently producing meaningless group standard errors (#5).
- Documented reducer output assay names (`reduce()` and the `ols:voxelwise`
  topic), the single-contrast scope of `gds_from_nifti_maps()`, and the
  filename pairing contract for `nifti_source(beta=, se=)` (#2, #3, #4).

## NIfTI raw-map ingestion
- Beta-only NIfTI sources now materialise as realised GDS objects by adding a synthetic `var = 1` assay with a warning, matching `gds_from_neurovols()` behavior for raw maps without uncertainty images.
- Documented beta-only `gds_from_nifti_maps()` workflows and the recommendation to use `ols:voxelwise` rather than fixed/random-effects meta-analysis when the variance assay is synthetic.
- Tightened `gds_from_nifti_maps()` contrast relabeling for one-contrast raw-map layouts.
- Added scalar-map workflow helpers: `gds_from_scalar_maps()` / `as_scalar_map_gds()`, `group_ols()`, `one_sample()`, `two_sample()`, and `write_nifti_assays()` with a per-file manifest.

## CLI overhaul
- Expanded the bundled `fmrigds` CLI into a plan-oriented interface with `probe`, `plan`, `preview`, `run`, and `list` commands.
- Added saved-plan workflows via `--save-plan` / `--load-plan`, plus repeatable passthrough flags for adapter, reducer, post-hoc, and writer options.
- Added CLI support for attaching subject/sample/contrast metadata tables, mask policies, preview tables, and registry inspection.
- Added a new `cli-workflows` vignette covering the main command patterns and advanced control flags.
- Added focused CLI tests covering plan construction, JSON output, raw previews, and reducer registry listing.

## Sprint 10 / Repeated-measures LMM polish
- Added restricted repeated-measures Gaussian LMM reducers: `lmm:ri` and `lmm:ri_slope1`.
- Added variance-aware `lmm:ri_knownvar` and `lmm:ri_slope1_knownvar`
  reducers. They fit `diag(var) + vc_resid * I + Z G Z'`, reject synthetic or
  nonpositive variances, and are numerically checked against
  `metafor::rma.mv()`.
- Added `theta_mode = "pooled"` and `theta_mode = "voxelwise"` for shared- vs sample-specific variance parameters.
- Added long-table repeated-measures ingestion via `contrast_data_cols`, so contrast metadata can be extracted directly from tabular sources.
- Hardened the low-rank LMM kernels against numerical asymmetry in intermediate SPD matrices.
- Expanded mixed-model tests to cover `lme4` parity, pooled/voxelwise equivalence for identical responses, and sample-specific theta recovery.
- Added a dedicated repeated-measures vignette and reducer-specific documentation for the supported LMM contract.
- Added CI coverage for `lme4`-backed restricted LMM parity tests plus a scheduled benchmark workflow.
- Warm-started voxelwise theta optimization from pooled and previous-sample fits to reduce repeated optimizer cold starts.

## Release-track cleanup
- Aligned package metadata, docs, and provenance fields around the `fmrigds` name.
- Replaced scaffold-era package documentation with a user-facing package overview.
- Added console print methods for realised GDS objects and plans.
- Tightened README examples and installation guidance to reflect the current package surface.

## Sprint 9 / GDS-first integration
- Added in-memory tabular support: `gds(<data.frame>)` now works via the tabular adapter (no temporary files needed).
- Added `roi_col` alias in tabular ingestion to treat ROI/parcel labels as the sample axis.
- NIfTI source normalization: adapters now accept `list(beta=..., se=...)`, directories, or vectors; classification by filename patterns for beta vs se.
- Introduced an in-memory adapter and `as_plan.gds()` so verbs like `reduce()`/`posthoc()` accept realized GDS directly.
- Added ergonomic alias `plan(x)` for `as_plan(x)`.
- Relaxed `as_gds()` to accept 2-D inputs and standardized all assays to 3-D `[sample × subject × contrast]` shapes.
- Auto-derivation of `var` from `se` (and vice versa when required) in reducer/posthoc preflight.
- Implemented spatial FDR (`fdr:spatial`) posthoc with group-wise Simes + weighted BH; documented usage and options.
- Promoted OLS covariance triangles to assays (`cov:<term_i>:<term_j>`) while retaining attachments for metadata.
- Added S3 accessors for plans: `subjects.gds_plan()` and `contrasts.gds_plan()`.
- New helper `nifti_source(beta=NULL, se=NULL)` for explicit NIfTI list sources.

Guidance for integrators (fmrireg):
- Prefer `gds(df, format="tabular", roi_col="roi")` or `as_gds(df, mapping=list(roi="roi", ...))` over temporary CSV writes.
- Use `plan(gds_obj)` or `as_plan(gds_obj)` to chain `reduce()`/`posthoc()` on realized results.
- Expect consistent 3-D assay shapes; 2-D inputs are upcast automatically.

## Sprint 6
- Added an HDF5 storage adapter (`gds-h5`) with probe and block-read support so plans can lazily stream assays from disk.
- Documented the HDF5 layout under `inst/schemas/hdf5.md` and wired helpers for writing simple gds stores.
- Expanded tests to cover the new adapter and serialization pipeline.

## Sprint 7
- `compute()` now supports `sink = "h5"` and `write_out()` queues, emitting provenance-aware `gds-h5` stores (with tests).
- Map families registered on plans/GDS are serialised under `/gds/alignments`, rehydrated at load time, and available via `align(plan, "<name>")`.
