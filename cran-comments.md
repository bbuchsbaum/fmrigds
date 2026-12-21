## Submission status

First submission, version 0.1.0.

All five optional packages in `Suggests` that are not on CRAN are published as
clean non-development releases on <https://bbuchsbaum.r-universe.dev> (declared
in `Additional_repositories`) and confirmed available in `src/contrib/PACKAGES`:

- `fmridataset` 0.12.0
- `fmristore` 0.2.0
- `multidesign` 0.2.0
- `neurotabs` 0.1.0
- `neurothresh` 0.1.0

`DESCRIPTION` has no `Remotes:` field and no `.9000` version requirements.
OpenMP and `data.table` thread usage defaults to at most two threads unless
explicitly configured by the user.

## Test environments

- Windows Server 2022 x64 (win-builder, R 4.6.2 release, GCC 14.3.0)
- Ubuntu Linux (GitHub Actions, R-release with OpenMP + `NOT_CRAN=true`, R-devel, and `_R_CHECK_DEPENDS_ONLY_=true`)
- Windows Server x64 (GitHub Actions, R-release)
- macOS arm64 (GitHub Actions, R 4.6.2; local macOS arm64, R 4.5.1 with TinyTeX `pdflatex`)

## R CMD check results

- **win-builder (Windows Server 2022, R-release 4.6.2):** 0 errors, 0 warnings, 1 note:
  - `New submission` (with all five `Additional_repositories` packages resolved `yes`).
  - Examples, `testthat` suite, vignettes, PDF manual, HTML manual, and installed size all passed (`OK`).
- **GitHub Actions (`R CMD check --as-cran --no-manual`):**
  - Ubuntu R-release (OpenMP, `NOT_CRAN=true`, modern HTML Tidy): 0 errors, 0 warnings, 0 notes (`4,315` passing tests, including OpenMP fork safety).
  - Ubuntu R-devel (modern HTML Tidy): 0 errors, 0 warnings, 0 notes.
  - Ubuntu `_R_CHECK_DEPENDS_ONLY_=true` (zero optional Suggests): 0 errors, 0 warnings, 0 notes.
  - Windows R-release: 0 errors, 0 warnings, 0 notes.
  - macOS arm64 R-release: 0 errors, 0 warnings, 0 notes.
- **Local macOS arm64 (R 4.5.1):** 0 errors; installed size 4.3 MB (`doc/` 1.4 MB); PDF manual `OK`; `urlchecker::url_check()` verified all 13 URLs.

## Downstream dependencies

This is a new submission; there are no downstream dependencies.
