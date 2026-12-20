## Submission status

First submission, version 0.1.0.

The optional packages `fmristore`, `fmridataset`, `multidesign`, `neurotabs`,
and `neurothresh` are hosted on <https://bbuchsbaum.r-universe.dev> (listed in
`Additional_repositories`). The package defaults to at most two OpenMP and
`data.table` threads unless configured otherwise.

## Local check on 20 December 2026

Source tarball: `fmrigds_0.1.0.tar.gz`
SHA-256: `5d1f41760591e737f6ea3b16c778f9a01c2352f562673436e03af53f90ee5aff`

`R CMD check --as-cran --no-manual` with `_R_CHECK_DEPENDS_ONLY_=true` (offline
sandbox on macOS arm64, R 4.5.1, Apple clang 21.0.0) completed with **0 errors**:

- Installed package size: **4.3 MB** (`doc/`: **1.4 MB**; no size NOTE).
- Top-level files, Rd files/codoc/examples, S3 consistency, and all 8 vignette
  rebuilds passed with **0 errors, 0 warnings, 0 notes**.
- Test suite (`testthat`): **4,021 pass, 0 fail, 0 warnings** (35 skipped for
  unavailable optional `Suggests` / `NOT_CRAN`).
- The two local check warnings were environmental:
  1. Apple clang 21 reporting `-Wunknown-warning-option` on R 4.5.1's own
     `R_ext/Boolean.h` (`-Wfixed-enum-extension`).
  2. Unexported-object warnings against locally installed older `fmridataset`
     0.8.9 / `multidesign` 0.1.0 (resolved once clean non-`.9000` upstream
     releases are published on R-universe and `DESCRIPTION` floors updated).
- Offline note: timestamp check could not verify current time without internet.

## Pending pre-submission external checks

Before CRAN upload:
- Publish clean non-`.9000` releases of `fmridataset`, `multidesign`, and
  `neurotabs` to <https://bbuchsbaum.r-universe.dev> and update `DESCRIPTION`
  `Suggests` floors accordingly.
- Run online `R CMD check --as-cran` across macOS (with `pdflatex` + modern
  `tidy`), Linux (with OpenMP + `NOT_CRAN=true`), Windows (`win-builder`
  R-release and R-devel), and R-devel.
