# fmrigds release audit, 12 December 2026

**Hold submission.** The most serious failures can change the sign of an effect, pair one person's data with another person's covariates, or replace a complete export with a preview. The package tests pass on a suitable installation.

I reviewed the checked-out branch `fix/spatial-mapping-reducers` at `f5b4bcf`, version 0.1.0.9002. This is a review. No package source, tests or release files changed. Paths below start at the repository root. Letters refer to [runnable probes](probes.R) and their [observed output](results.txt). Each probe uses synthetic inputs. The script catches expected and unexpected errors so subsequent probes still run. Read the output rather than relying on its exit code.

## Stop-ship findings

| Probe | Observed failure | Cause and recommended regression |
|---|---|---|
| U | After writing six rows, calling `preview(p, n=1)` on the same plan replaced the file with one row. | `R/summary.R:187–195` passes writes through to `R/compute.R:202–206`. Strip writes from previews including CLI previews. Assert existing files are byte-identical and missing files stay absent. |
| A | Reversing the subject block gave s1 the value 6 and s6 the value 1. Reversing contrasts also kept the old names. A shorter subject block failed. | `R/compute.R:80–92,295–301,497–515` updates only the sample axis. Apply each accepted selector to identifiers and keyed tables before fitting. Test with a slope, unequal group sizes and multiple contrasts. Reject unsupported adapter selectors. |
| R | Reordering a CSV between planning and execution silently assigned all six effects to the wrong people. | `R/gds-verb.R:137–158`, `R/adapter-tabular.R:137–169`, `R/compute.R:34–92`. Reconcile live keys against the probe before using its labels, or reject changed inputs. |
| B | A beta-only NIfTI analysis correctly refused fixed effects. After an HDF5 round trip it accepted synthetic unit variances and reported SE 0.7071. | `R/h5-write.R:82–90` writes metadata. `R/adapter-h5.R:125–136` reconstructs only version and path. Persist and restore variance provenance explicitly. Test that real unit variances still work and placeholders remain blocked after slicing and reload. |
| AH | The same Welch formula gave +3 before HDF5 and −3 after reload. | `R/h5-write.R:139–144` stores factors as character. Restore levels, order and contrasts. Check the design matrix and coefficient interpretation across storage formats. The JSON writer also uses this helper. |
| AD | A covariate named beta replaced effects 1–6 with 101–106 in a CSV when including column data. | `R/write-exporters.R:29–61`. Reject collisions with assay and axis names before writing. Parquet shares this frame builder. |
| M, N | A mask translated by 100 world units was accepted. Common masks also treated translated grids as aligned. Intersection left two metadata rows for one voxel. Union returned positions 1,2 for one object and 2,3 for the other. | `R/adapter-nifti.R:264–293`, `R/space-utils.R:42–49,107–147`. Check affines as well as dimensions. Subset all row metadata. Use a common ordered union and fill missing values explicitly, or reject unsupported unions. |
| AB, AC | After reversing A,B, a map declared on A,B selected B's value 20 for target A. Duplicate packed index 1 silently discarded the first value at NIfTI export. | `R/map-exec.R:9–44` checks length only. Check declared source and target identity including ordering. `R/space.R:134–158` and `R/write-exporters.R:176–189` need unique integral voxel indices consistent with the mask. |
| D, E, T | With missing outcomes only 12 of 20 balanced assignments yielded defined two-sample t statistics. Four were extreme. Both p and single-feature FWER were 4/20 = .20, versus 4/12 = .333 conditional on valid assignments. A matrix of 99 zero sign rows yielded .01. Equal-magnitude sign flips also produce undefined null statistics. | `src/reducers_core.cpp:468–472,483–493,589–610,638–740`, `R/reducers-core.R:504–567`. Validate signs, group counts and labels before coercion. Define admissible resampling under missingness. Until validated, reject unsupported cases. A featurewise denominator change alone does not establish valid joint max-statistic inference. |
| AK | On a deliberately heterogeneous six-subject fixture, REML reported τ² 0.571 and effect +0.157. At τ² 1717.3 the restricted log likelihood was **5.19 units higher** and the effect −20.68. | `R/reducers-core.R:87–126` stops expanding after the first downhill interval. Independent likelihood from five adjacent subject differences proves a better solution exists. Compare multiple candidate peaks and the zero boundary. This example establishes failure, not its prevalence. |
| W | Deleting s1 where s1 already had missing values changed the BH results relative to actual refitting. For feature 1 the reported adjusted p was .17949 versus .14548. | `R/examination-diagnostics.R:452–473` correctly records a zero change in the statistic, but `R/examination-conclusion.R:39–45` subtracts one df everywhere. Use the featurewise contribution indicator and compare all adjusted values with brute-force deletion. |
| G, H | Fisher converted p = −1 combined with .5 into p ≈ 3.46 × 10⁻²⁹⁸. A tabular factor containing 10 and 20 became 1 and 2. | `src/reducers_core.cpp:404–427`, `R/adapter-tabular.R:177–187`. Reject probabilities outside [0,1]. Parse factor labels explicitly and report nonnumeric effects instead of suppressing conversion warnings. |

## Other reproduced defects and limitations

- **C, K** — HDF5 scores 42 and 75 became two missing values for positional row data with named samples. Align rows before indexing by label in `R/h5-write.R:32–37`. Subsetting after a lazy OLS reduction retained two covariance columns for one sample. Invalidate or slice newly created attachments too in `R/compute.R:125–132,159–162`.
- **O, Q, AI** — Saving a realised memory source failed on class group_data. A CSV plan with custom signs saved but reloaded signs as a list. A saved NIfTI plan lost mask indices, spatial dimensions and contrast count. Preserve typed source fields and nested option matrices in `R/plan-serialization.R:23–39,178–184,370–416`. Test execution after reload, and explicitly document or reject unsupported source types.
- **P** — Swapping the age covariate order changed an OLS slope from +1 to −1 with the same provenance digest. `R/compute.R:250–255` hashes source and nodes, omitting attached covariates. The design hash is separate. Include the realised design, selections and source identity in an execution fingerprint.
- **V** — Adding two unused factor levels doubled spatial q-values from (.02, .40) to (.04, .80). Drop unused levels before counting groups in `R/posthoc-fdr-spatial.R:38–73`. **S** — A zero-weight subject satisfied the Stouffer minimum of two in `src/reducers_core.cpp:386–397`. Define eligibility by actual contribution.
- **AE, AF, AJ** — One-subject Fisher retained raw p = .01 when group p was missing at minimum two. Nonspatial permutation BH failed even with explicit source p_perm = .03. Start group results from reducer outputs and resolve the requested p source before deriving a bare p. See `R/reduce-exec.R:244–271,314–328` and `R/posthoc-exec.R:6–12`.
- **L, X** — Adding 10⁹ to both groups changed t from 3.098 to NA. An intercept and predictor 100001–100006 gave an NA slope where QR returned 1.3714. Use centered sums for permutation variances and QR for OLS instead of inverting normal equations. See `src/reducers_core.cpp:498–515,693–712`, `R/reducers-core.R:943–1004`.
- **AA, I, Z** — The package's own numeric voxel CSV failed reimport because sample labels had to be character. Normalize at `R/adapter-tabular.R:78–89`. An identity map rejected beta plus SE, a valid object. Derive variance first in `R/map-exec.R:24–34`. Fixed effects on z-only data failed with an internal array error. Check remaining requirements in `R/reduce-exec.R:314–328`.

## Resource use and coverage

**Y** recorded a single 50,000-sample read for a two-sample subset followed by fixed effects. Ordinary GDS execution reads before applying plan nodes in `R/compute.R:63–92`. Push safe leading selections into capable adapters. The bounded-block claim in DESCRIPTION should identify the paths that implement it, including `R/scan-exec.R` and `R/frame-fit.R`. Global corrections and spatial permutation maxima need whole-family semantics.

Static concerns worth profiling include full image extraction before NIfTI slicing (`R/adapter-nifti.R:506–516`), full nftab allocation before selection (`R/adapter-nftab.R:428–461`) and full fmristore dataset reads (`R/adapter-fmristore.R:478–496,630–632`). No whole-brain speed or peak-memory benchmark was run.

**Controls** — AG compared 40 features, including 15 with missing data, against independent weighted means, DL moments, lm and t.test. Maximum absolute error was below 8 × 10⁻¹⁶. F correctly rejected missing group labels for generated permutations. J correctly adjusted ordinary two-subject Fisher results. These checks do not validate every model or missingness mechanism.

## CRAN readiness

[Full check](check.txt) on macOS arm64, R 4.5.1, with PDF manual and vignettes, completed with **0 errors, 2 warnings, 3 notes**. Installed tests passed 3,928 assertions with 10 skips. [Non-CRAN run](extra-tests.txt) passed 3,946 with 3 skips. Initial non-CRAN runs aborted in rgl/X11 OpenGL initialization. Headless mode succeeded. Arrow emitted sandbox CPU-query diagnostics.

1. Declare withr in Suggests or remove its test dependency (`tests/testthat/test-nifti-t-df.R:13–68`). The other warning originated in R's Boolean.h under Apple clang 21. Recheck on a matching toolchain. Local HTML Tidy was too old for validation.
2. Update DESCRIPTION and `cran-comments.md`. The build still contains Remotes and development version 0.1.0.9002. The local untracked UPSTREAM-ISSUES-from-fmrireg.md entered the tarball. Build the candidate from clean release sources. Two PMC links returned 203 during incoming checks.
3. The check and a separate unfiltered query of the [declared source repository](https://bbuchsbaum.r-universe.dev/src/contrib/PACKAGES) found fmridataset but no multidesign, neurotabs or neurothresh. The availability statement in cran-comments.md needs updating. Installed multidesign 0.1.0 lacks design_spec and [fails the frame tests](old-dep.txt). The suite passed with local 0.1.0.9000. Require a compatible API/version and verify availability on a fresh machine.
4. Repeat on R-devel, Linux with OpenMP, and Windows. The Linux fork test and two neurothresh checks were skipped. The current GitHub workflow in `.github/workflows/R-CMD-check.yaml` targets Ubuntu. I did not inspect hosted runs.

## Reproduction

Run `Rscript --vanilla notes/cran-audit/probes.R` with this package installed and RNifti, neuroim2 and hdf5r available. The audit used a temporary library ahead of the user's normal libraries. The default build failed to load with ___kmpc_dispatch_deinit. With user Makevars disabled the linker could not find emutls_w. A temporary serial Makevars with Homebrew Fortran libraries allowed the following local check. No global settings were changed.

```sh
# From the repository root on this Mac
root=$PWD
d=$(mktemp -d)
mkdir "$d/lib"
export R_LIBS="$d/lib" R_MAKEVARS_USER="$d/Makevars"
echo 'FLIBS = -L/opt/homebrew/opt/gcc/lib/gcc/current -lgfortran -lquadmath' > "$R_MAKEVARS_USER"
R CMD INSTALL -l "$d/lib" ../multidesign
cd "$d"
R CMD build "$root"
R CMD check --as-cran fmrigds_0.1.0.9002.tar.gz
R CMD INSTALL -l "$d/lib" fmrigds_0.1.0.9002.tar.gz
Rscript --vanilla "$root/notes/cran-audit/probes.R"
cd fmrigds.Rcheck/tests
RGL_USE_NULL=TRUE NOT_CRAN=true OMP_NUM_THREADS=1 Rscript --vanilla testthat.R
```

The audit tarball was `/private/tmp/fmriaudit.saKjXK/fmrigds_0.1.0.9002.tar.gz`, SHA-256 `190cae682acb5d2c6188060ff214452cae4dfc4f2611264fc308d31d79f7a759`. It is not a submission candidate. The review combines package-wide automated checks, targeted source review and synthetic counterexamples. It does not certify every line, optional adapter, CLI path, report, native thread configuration or real dataset.
