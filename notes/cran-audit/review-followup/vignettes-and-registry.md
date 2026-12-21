# Vignette review and dependency publication, 13 December 2026

The eight articles rebuild on macOS arm64 with R 4.5.1. The visualization
branch improves the teaching examples, especially the spatial FDR and
whole-brain comparisons. Hold the release. Neither version is ready to ship.

## Findings in order of consequence

1. **The getting-started NIfTI example cannot run as printed.**
   In `vignettes/fmrigds.Rmd`, chunk `nifti-catalog`, the beta pattern also
   matches `varcope1.nii.gz`. The reader correctly refuses the overlap.
   [FSL defines VARCOPE as variance](https://fsl.fmrib.ox.ac.uk/fsl/docs/task_fmri/feat/feat_output.html).
   With betas 1 and 5 and variances 1 and 4, anchoring alone gave a fixed
   effect of 1.235294 because the example labels the variances as standard
   errors. The correct answer is 1.8. Select one contrast per subject and
   use `map_assays(beta = "^cope1[.]nii", var = "^varcope1[.]nii")`.
   Fix the same hint in `R/catalog.R` near line 1081. Test with two small
   synthetic subjects. This problem affects both versions.
2. **The visualization branch adds a CRAN check error.** The HTML article
   omits the plot footnote, but the `examine_group` help example draws it.
   The default PDF device failed on the Greek tau in the caption from
   `R/examination-plot.R` lines 204–206 at `626fe4c`. I reproduced the failure
   and confirmed that replacing the symbol with `tau^2` in the displayed
   caption worked. Also declare `colour` alongside the existing ggplot
   variables for `after_scale(colour)` at line 849 to resolve the new NOTE.
3. **The current FDR guide misreads its results.** In
   `vignettes/as-plan-and-spatial-fdr.Rmd`, after `fdr-comparison`, the text
   implies that all three occipital ROIs miss the 0.05 cutoff. Their BH
   q-values are 0.01748, 0.01837 and 0.91439. The regional q-value is
   0.02296. It does not establish an effect at ROI 6. The redesigned
   comparison and table at `626fe4c` get this right. Its introduction
   should also distinguish regional tests from within-region inference.
4. **The HDF5 guide skips all 11 R snippets.** Both versions of
   `vignettes/fmristore-ingestion.Rmd` show character IDs in the subject
   block. This raised `Invalid subject block index`. Match IDs to verified
   positions first. The unlabeled 12-parcel, two-subject, three-timepoint
   fixture returned `t1, t2, t3` and `t1` for the mean. The guide shows
   zero-padded names and `mean`. Use the fixture from
   `tests/testthat/helpers-generate-test-fixtures.R` to teach a working
   subset and qualify the promise of perfect metadata fidelity.
5. **The current mixed-model guide makes a build depend on timing.**
   `vignettes/repeated-measures-lmm.Rmd` line 629 requires a strict elapsed
   time ordering. The redesign reports speed separately from its numerical
   assertions. Keep that change.

## What the checks establish

The release archive beginning `daf3672f` and an isolated copy with all
11 changed files from [626fe4c](https://github.com/bbuchsbaum/fmrigds/commit/626fe4c)
both rebuilt all eight articles. I inspected the rendered figures, including
the revised group plots with the accompanying R code. The combined
archive beginning `4064ab9c` gave 1 error, 1 warning and 3 notes under
`R CMD check --as-cran`. Its tests passed 4,150 assertions with 10 skips.
The original archive gave 0 errors, 1 warning and 2 notes. The check logs
are in `release` and `viz-release` under `/tmp/fmri-recheck.0QN3Sb`.
The installed documentation measured 2.8 and 2.9 MB respectively.

The whole-brain simulation had 2,560 finite adjusted p-values per method.
At 0.05 max-T selected 9 of 75 planted voxels and none outside. TFCE and
cluster mass each selected 72 inside and 3 outside. The redesigned figure
shows why detection of a cluster does not locate every active voxel.
The skipped whole-brain NIfTI example wrote six maps from 35 synthetic
subject files, and the skipped introductory HDF5 round trip recovered 1.8.
These are synthetic checks. There was no real cohort or cross-platform run.

## Registry

[Registry commit b77ac36](https://github.com/bbuchsbaum/bbuchsbaum.r-universe.dev/commit/b77ac36e3a5984a3d8af72a91c7672082ed29404)
adds exactly three entries. The local revision, tracking reference and
remote main matched. I installed and ran `R CMD build` with vignettes on
the public source revisions below.

| Package | Version | GitHub revision |
|---|---|---|
| multidesign | 0.1.0.9000 | [2ed3f30](https://github.com/bbuchsbaum/multidesign/commit/2ed3f30cdce1d96541bb84b34e0826cc0b8a298a) |
| neurotabs | 0.0.0.9000 | [5fcdcdb](https://github.com/bbuchsbaum/neurotabs/commit/5fcdcdb75ce6c3c81e73fc7871d8e19629180fdc) |
| neurothresh | 0.1.0 | [b5ee741](https://github.com/bbuchsbaum/neurothresh/commit/b5ee741c59018fb66e694b19357ad7de1793f5d8) |

With those copies and R-universe builds of fmristore 0.2.0 and fmridataset
0.11.0.9000, fmrigds passed 4,168 assertions with three skips. One fork
test skips on macOS. Two checks require compiled TFCE or headers missing
from this neurothresh revision.

The [source index](https://bbuchsbaum.r-universe.dev/src/contrib/PACKAGES)
had no package entries for the three new registrations at 22:25 EST.
Verify fresh installations from that index and rerun incoming checks before
submission. The [last pre-push sync](https://github.com/r-universe/bbuchsbaum/actions/runs/49199924185/job/151354856786)
failed because the registry lists `phynd` and the source now identifies
itself as [fmriphysio](https://github.com/bbuchsbaum/fmriphysio/blob/main/DESCRIPTION).
The [sync code](https://github.com/r-universe-org/sync/blob/bf3ed640865ac587f6d9852f2f3384ff5ad74665/R/monorepos.R#L121-L172)
tries packages individually before reporting failures. Check each new
package independently. No other registry entries were changed.
