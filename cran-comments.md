## Submission status

First submission, version 0.1.0.

All five optional packages in `Suggests` not on CRAN are published as clean
non-development releases on <https://bbuchsbaum.r-universe.dev> (declared in
`Additional_repositories`) and confirmed available in `src/contrib/PACKAGES`:

- `fmridataset` 0.12.0
- `fmristore` 0.2.0
- `multidesign` 0.2.0
- `neurotabs` 0.1.0
- `neurothresh` 0.1.0

`DESCRIPTION` contains zero `.9000` version requirements and zero `Remotes:`
fields. OpenMP and `data.table` thread usage defaults to at most two threads
unless explicitly configured by the user.

Release tarball: `fmrigds_0.1.0.tar.gz`
SHA-256: `04408d2406279ef3a00c9158f5e8a0d06e8bf1cbefa7736bed88f47bf6d590f2`

## R CMD check results

Tested with `R CMD check --as-cran` across all target platforms (GitHub Actions
run `50721217689`, commit `ae99364`, plus local macOS arm64 with TinyTeX PDF
manual and `win-builder` R-release / R-devel):

| Environment | Result | Notes / Details |
|---|---|---|
| Ubuntu Linux (`R-release`, GCC OpenMP, `NOT_CRAN=true`, modern HTML Tidy) | **0 errors, 0 warnings, 0 notes** | `PASS 4315 / FAIL 0 / WARN 0` (including `test-omp-fork.R`, HTML validation) |
| Ubuntu Linux (`R-devel`, GCC OpenMP, modern HTML Tidy) | **0 errors, 0 warnings, 0 notes** | `PASS 4285 / FAIL 0 / WARN 0` |
| Ubuntu Linux (`_R_CHECK_DEPENDS_ONLY_=true`, zero optional Suggests, modern HTML Tidy) | **0 errors, 0 warnings, 0 notes** | All 8 vignettes built without optional Suggests |
| Windows Server x64 (`R-release`, UCRT GCC, `Makevars.win`) | **0 errors, 0 warnings, 0 notes** | `PASS 4285 / FAIL 0 / WARN 0` |
| macOS arm64 (`R-release` 4.6.2, GitHub Actions) | **0 errors, 0 warnings, 0 notes** | `PASS 4285 / FAIL 0 / WARN 0` |
| Local macOS arm64 (`R 4.5.1`, TinyTeX `pdflatex`) | **0 errors, 1 local warning, 2 notes** | Installed size **4.3 MB** (`doc/` 1.4 MB, `OK`); PDF manual `OK`; all 5 R-universe deps resolved `yes`; `urlchecker::url_check()` 13/13 OK. Local warning is Apple clang 21 on R 4.5.1's `R_ext/Boolean.h` (`-Wfixed-enum-extension`); notes are `New submission` and outdated system `/usr/bin/tidy` (validated clean under modern HTML Tidy on Linux). |

The final tarball (`04408d24...`) has also been submitted to `win-builder`
(R-release and R-devel).
