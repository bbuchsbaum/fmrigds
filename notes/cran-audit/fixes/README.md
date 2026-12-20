# Verification of the ten requested repairs

This supplements the original audit of f5b4bcf. The audit results one directory up describe the code before the changes. This folder records the local working tree on 12 December 2026.

| Audit probes | Checked behavior | Regression tests in tests/testthat |
|---|---|---|
| A, R | Subject and contrast labels, design rows and arrays follow selections. Execution rejects changed file axes. | test-release-integrity.R |
| AH | HDF5 Welch estimate stays +3. Ordered factors, unused levels and custom coding survive. | test-release-integrity.R |
| B | Synthetic variance blocks weighted analysis after reload and subsetting. This includes the older JSON-only flag. | test-release-integrity.R |
| U | Preview preserves all six rows, leaves existing bytes untouched and creates no new export. | test-release-integrity.R |
| AK | Estimated effect −20.67958, variance component 1717.305 and log likelihood −22.44124 agree with the adjacent-difference likelihood. | test-random-inference.R |
| D, E, F, T | Invalid assignments and undefined statistics on observed eligible features stop inference. The 12 valid draws out of 20 cannot by themselves justify a joint maximum distribution. | test-perm-validity.R |
| M, N | An origin shift of 100 is rejected. Union masks represent absent voxels as missing. | test-release-integrity.R |
| W | BH-adjusted p for feature one is 0.14547645. Featurewise results agree with direct refits. | test-examination-conclusion.R |
| G | Fisher rejects negative and above-one inputs. Exact zero and one are supported. | test-release-integrity.R |
| O, P, Q, AI | Memory, CSV with a sign matrix and NIfTI plans run after reload. Changed covariates change the digest. | test-plan-fidelity.R, test-release-integrity.R |

Run the original probes.R with an installed build to reproduce probes.txt. The script catches errors deliberately, including the refusals above. It also exercises unrequested failures. For example AD, AB and AC still need attention before release. Old files without factor levels must be rebuilt from the original data where reference order matters. Only load trusted plans, as they can include serialized R objects.

Run reference.R to compare 13 features against stats::t.test for 256 sign patterns and 70 balanced allocations. Each row in reference.txt reports the design and maximum absolute errors for t, raw p and family-wise p. Both p errors were zero. Run stress.R to compare each of 1,000 REML fits with a grid including zero and 281 positive points. The grid checks the optimizer with the package objective. The independent statistical reference is probe AK.

The OpenMP run in openmp.txt used two threads on macOS arm64 with R 4.5.1 and a temporary Makevars linking Homebrew libomp and gfortran. The serial check used a temporary gfortran library path. Neither changed user configuration.

Final source archive fmrigds_0.1.0.9002.tar.gz SHA-256 35a89da8dbc73fc3f14fb5487e1ee5bab26e67df9924c1a814eca329f71cfd0a. Check results in check.txt and serial.txt show 4,031 passing assertions, 10 skips and no test failures. The two warnings concern R_ext/Boolean.h and withr. The three notes concern incoming feasibility, a top-level Markdown file and HTML Tidy. The separate OpenMP suite passed 4,049 assertions with three skips.
