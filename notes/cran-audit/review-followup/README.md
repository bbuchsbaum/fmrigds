# Independent review follow-up, 13 December 2026

This is local evidence for fmrigds 0.1.0 in the working tree on f5b4bcf.
The earlier audit and first repair logs describe different builds.

## Findings

- The original refusal policy stopped on ordinary partial coverage. The reviewer fixture with 4+4 observations now runs for all 20 seeds. See load-all.txt and tests/testthat/test-perm-validity.R. The latter covers NaN, ineffective sign flips, offset stability, assignment counts and spatial inference.
- Subject positions are declared in register_reducer() via subject_options. A custom option of ambiguous length stops under a changed subject block. The matrix dimension or vector position must be declared. The test case uses c(w = 1L).
- Automatic row names remain positional. The combined regression in test-audit-axis-export-integrity.R follows scores 42, 75, 30 for sample labels 3, 1, 2 through JSON, sample blocks and HDF5. The same file checks the synthetic variance marker in data frames, CSV and Parquet, as well as AD, AB and AC.
- test-review-followup.R covers changes to the source after probing, missing adapter columns and custom reducer alignment. test-adapter-nftab.R covers changed NFTab subject order. The fmristore parcel fixture uses the public dataset layout directly.
- Typed JSON replaces opaque R payloads for sources, options and operators. Legacy source and option payloads are refused. Only legacy map families have a trusted opt-in. Plan version 2 covers source probes and plan metadata. The two historical unversioned digest layouts are recognized. legacy.txt records execution of the two reviewer-supplied old plans with warnings promoted to errors. Treat plans as instructions when executing them. The checksum detects changes and does not authenticate the author.

## Permutation evidence

The null assignment must be exchangeable, including the missingness pattern.
A feature with an undefined observed statistic gets no p-value.
The marginal comparison conditions on having a defined statistic. Its p-value is
(one plus the number of defined draws at least as extreme as observed) divided by
(one plus the number of defined draws). A feature without a defined null draw gets one.
On the sparse audit example this is 4/12. Counting all draws in the denominator
would reproduce the original 4/20.

Each assignment, including the observation, uses the same family of features
for max-T. An undefined statistic contributes minus infinity to its directional
maximum. In particular, a feature undefined at the observed assignment can
contribute to a different assignment. Joint counts retain every draw. The
reported adjusted p-value is the larger of that max-T p-value and the
conditional marginal p-value. This can only reduce rejections versus the full
max-T test. TFCE and cluster maps also use the full set of joint draws.

Run exchangeability.R against the installed package. For each of 40 synthetic
datasets with 10 features and fixed missingness, it treats all 70 balanced
assignments of eight subjects as observed in turn. Marginal and adjusted results
match direct R enumeration for all 2,800 assignments. Worst family rejection
rates across datasets were 0.02857, 0.08571 and 0.20 at cutoffs 0.05, 0.10 and
0.20. This is finite evidence under a sharp randomization null. It does not
establish validity with nonexchangeable subjects or arbitrary missingness.

## Release gate

**Update, 14 December.** All five optional dependencies installed from
R-universe and passed the availability check. See the [retry results and
upstream patches](universe-retry.md). The earlier index results below are
historical.

**Update, 13 December, evening.** The three registrations were pushed in
[b77ac36](https://github.com/bbuchsbaum/bbuchsbaum.r-universe.dev/commit/b77ac36e3a5984a3d8af72a91c7672082ed29404).
See the [publication and vignette review](vignettes-and-registry.md) for the
new evidence. The following paragraph describes the earlier check.

The source package indexes checked by R are recorded in availability.txt and
check.txt. universe.patch is an unapplied proposal for the sibling
bbuchsbaum.r-universe.dev/packages.json. It passed git apply --check.
The direct required dependencies in the three local DESCRIPTION files had
matching package names in the combined indexes or R itself. Builds, versions
on the default branches, and subsequent availability still need verification.
Do not submit until the three packages are available and the check has been
repeated. No changes have been published.

The broader audit is not closed. probes.txt records the rerun of the original
probes, including intentional refusals. Separate outstanding findings include
stale covariance attachments after reduction and subsetting (K), zero-weight
counts (S), unused spatial FDR levels (V), ill-conditioned OLS (X), and
permutation FDR inputs (AF/AJ). See ../README.md for the original scope.

## Local checks

- Default macOS toolchain, R 4.5.1, Apple silicon. The working directory
  rebuilt after pkgbuild::clean_dll(). The spatial kernel uses static scheduling
  and batches maps by thread count. The package links R's bundled OpenMP
  runtime. A temporary configuration linking Homebrew libomp alongside R's
  own runtime crashed during testing. Do not use that configuration.
- openmp.txt reports 4,168 passed, 0 failures, 0 test warnings and 3 skips.
  The fork test skips on macOS. Two comparisons need a neurothresh build with
  the native TFCE implementation and its installed header.
- serial-limited.txt reports 3,919 passed, 0 failures, 0 test warnings and
  26 skips. This installation used a temporary serial Makevars with the
  local Fortran library path. The test process searched an isolated folder
  of links to installed packages with CRAN-listed names plus base/recommended
  packages. The five optional packages fmristore, fmridataset, multidesign,
  neurotabs and neurothresh were verified absent. These were existing binaries,
  not a reinstall from CRAN. The separate tests with older package versions
  are recorded in old-multidesign.txt and old-fmridataset.txt.
- The first two additional test runs used the build immediately before
  wrapping one long as_gds() example in the PDF manual. The executable R
  expressions, compiled sources and tests are unchanged.
- testthat was built under R 4.5.2. The sandbox denied Arrow's CPU-cache
  probes, but Parquet tests completed with Arrow present.
- Of the 105 help pages with a direct NAMESPACE export alias, 78 now have
  runnable examples, up from 31. S3-only pages are outside that count.
  The installed doc directory is 2.8 MB. Some functions still lack examples.
- The workflow YAML parses locally. Hosted CI, Windows, Linux and R-devel
  have not been verified.

## Source archive

The checked archive is /tmp/fmri-recheck.0QN3Sb/release/fmrigds_0.1.0.tar.gz,
SHA-256 daf3672f2a954c36c12e628fcaa6a862bc86968258e38f71d079c1b7c2ff6b3d.
This is a temporary local artifact. It has not been submitted.
The two extended suites used archive abf1886a429946f5ecaba43e423335e0fe5dfbae68a3e86eaa6eeb6fe0d560e5.
I compared the archives. The differences were DESCRIPTION, three rebuilt
vignette HTML files, R/interop.R and man/as_gds.Rd. Parsing R/interop.R without
source references gave identical expressions. All tests and native sources
matched byte for byte.
