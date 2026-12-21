# R-universe retries, 14 December 2026

All three source packages are now installable. The first attempts failed
inside the R-universe metadata generator. Its CSV reads returned no lines.
I checked the two public files with R's `read.csv()` before requesting
retries. [crantogit.csv](https://r-universe-org.github.io/cran-to-git/crantogit.csv)
had 19,313 data rows and [universes.csv](https://r-universe-org.github.io/cran-to-git/universes.csv)
had 28,775. The GitHub connector lacked permission to rerun the workflows.
The R-universe dashboard's retry API accepted all three requests at 13:03 UTC.

| Published source | Original failed job | Result after retry |
|---|---|---|
| multidesign 0.1.0.9000 | [metadata log](https://github.com/r-universe/bbuchsbaum/actions/runs/49212138471/job/151394217655) | [Source and Wasm passed, seven platform errors](https://github.com/r-universe/bbuchsbaum/actions/runs/49212138471) |
| neurotabs 0.0.0.9000 | [metadata log](https://github.com/r-universe/bbuchsbaum/actions/runs/49212144688/job/151394199689) | [Source and Wasm passed, thirteen platform errors](https://github.com/r-universe/bbuchsbaum/actions/runs/49212144688) |
| neurothresh 0.1.0 | [metadata log](https://github.com/r-universe/bbuchsbaum/actions/runs/49212149987/job/151394215654) | [All fifteen passed](https://github.com/r-universe/bbuchsbaum/actions/runs/49212149987) |

The [source index](https://bbuchsbaum.r-universe.dev/src/contrib/PACKAGES)
served all three archives. Downloaded SHA-256 checksums and installed
RemoteSha values matched the respective package APIs. See
[check excerpts and revisions](universe-checks.txt).

## Proposed source changes

The patches were prepared against the public revisions above in separate
copies. Each passed `git apply --check` and produced the tested files byte
for byte on a fresh copy. They have not been applied to the public repositories.

- [multidesign patch](multidesign-universe.patch) against `2ed3f30` on
  `master`. The [test fixture](https://github.com/r-universe/bbuchsbaum/actions/runs/49212138471/job/151666033288)
  needs an `entity_frame`. The patch also uses the current public names
  `observation_blocks()` and `filter_observations()`.
- [neurotabs patch](neurotabs-universe.patch) against `5fcdcdb` on
  `main`. The [installed tests](https://github.com/r-universe/bbuchsbaum/actions/runs/49212144688/job/151666276855)
  used a source-only CLI path and a retired writer. The corresponding
  reader was also removed from fmristore 0.2.0. The patch tests the installed
  wrapper, reads stored parcel summaries by row with hdf5r and validates
  parcel membership and column order. The five HDF5 tests continue to run
  with current fmristore. All rows in two runs written by the earlier
  0.1.0.9000 writer also matched the original matrices with both dependency
  versions installed separately. Full voxel-level scans without summary
  data still require the old reader and were not tested.

## Local verification

On macOS arm64 with R 4.5.1, all three archive checks used
`R CMD check --as-cran`. Vignettes, examples and PDF manuals passed.

| Checked archive | Errors | Warnings | Notes | Passed | Skipped |
|---|---:|---:|---:|---:|---:|
| fmrigds 0.1.0 with published dependencies | 0 | 1 | 3 | 4,150 | 10 |
| multidesign with proposed patch | 0 | 1 | 2 | 1,106 | 0 |
| neurotabs with proposed patch | 0 | 1 | 4 | 997 | 0 |

The fmrigds check used the 13 December release archive beginning
`daf3672f` and a fresh library for the five R-universe dependencies.
All five were marked available in incoming checks. Other dependencies
came from existing libraries. See [cran-comments.md](../../../cran-comments.md)
for the remaining warning and notes. The checks do not qualify the
separate visualization branch.

The multidesign incoming warning concerns its development version, Remotes
and fmridataset dependency. Its test log recorded a tibble build-version
warning. The neurotabs compiler warning comes from R's Boolean.h. Its
notes include incoming metadata and the existing unqualified `setNames`
calls. The local clock check and HTML Tidy produced notes in both checks.
Remote checks of the patches remain outstanding.
