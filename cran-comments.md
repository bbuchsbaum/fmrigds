## Submission status

First submission, version 0.1.0.

On 14 December 2026 the incoming check found all five optional packages
from <https://bbuchsbaum.r-universe.dev>. I installed `fmristore` 0.2.0,
`fmridataset` 0.11.0.9000, `multidesign` 0.1.0.9000, `neurotabs` 0.0.0.9000
and `neurothresh` 0.1.0 from that repository's source index.

The frame interface requires `fmridataset` 0.11.0.9000 or newer and
`multidesign` 0.1.0.9000 or newer. Tests skip older versions.
GitHub dependency references live in the CI workflows. The package
defaults to at most two OpenMP threads.

## Local check on 14 December 2026

R CMD check --as-cran on macOS arm64 with R 4.5.1 completed with
0 errors, 1 warning and 3 notes. Examples, tests, vignette rebuilding
and the PDF manual passed.

- The install warning came from R's R_ext/Boolean.h. Apple clang 21
  reported an unknown diagnostic group (-Wfixed-enum-extension).
- The incoming note identified the new submission, the optional
  dependencies above and two PMC URLs returning HTTP 203 in the
  repeated-measures vignette.
- The timestamp check could not verify the current time.
- HTML validation was skipped because the local HTML Tidy is outdated.

The installed doc directory measured 2.8 MB.
