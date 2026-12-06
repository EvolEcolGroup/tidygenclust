# CRAN pre-submission checks (`dev`, 2026-12-06)

Checked branch `dev` at commit `27e5fdbd3f28c29b6839a9dded861ea95319ad55`
(`Version: 0.2.0.9006`) on `laptopX1gen14` (Ubuntu 26.04.1 LTS, R 4.5.2,
g++ 15.2.0, TinyTeX).

## Summary

- **Status:** Not yet ready to submit — code, documentation, URLs, tests,
  vignettes, PDF manual and linting are all clean, but release metadata must
  be updated before running remote checks (Step 9).
- **Blocking issues fixed:** 0 (no code or documentation fixes were needed).
- **Blocking issues still open:** 2 (release `Version` in `DESCRIPTION`,
  release heading in `NEWS.md`), plus stale `cran-comments.md` (to update
  after remote checks).
- **Local checks on `27e5fdbd`:**
  - `devtools::document()`: no changes to `man/` or `NAMESPACE`, no warnings
    (only `Config/roxygen2/version` bumped locally from `8.1.0` to `8.1.2`,
    not committed).
  - `spelling::spell_check_package()`: no real typos found.
  - `check_urls(".")`: 0 problems.
  - `check_returns_in_documentation(".")`: all 14 function pages have
    `@returns` (`\value`).
  - `check_examples_in_documentation(".", skip_internal = TRUE)`: all 12
    non-internal function pages have `@examples`.
  - Non-ASCII / data / top-level files: clean.
  - `lintr::lint_package()`: 0 lints.
  - `devtools::check(".", remote = TRUE, manual = TRUE)`: **0 errors |
    0 warnings | 3 notes** (plus 1 `INFO` on installed size `16.0Mb`).
    - Tests: `3901 PASS | 0 FAIL | 0 WARN | 4 SKIP` (optional external Python
      tools and BLAS thread control).
    - Examples (including `--run-donttest`), vignettes and PDF manual: all OK.
  - GitHub Actions on `dev` (`27e5fdbd`): `R-CMD-check.yaml`, `lint.yaml`,
    `pkgdown.yaml` and `test-coverage.yaml` all passed.

## Fixed on `cran-fixes-2026-12-06`

None — all fixable checks passed on `dev` (`27e5fdbd`). Only this report is
committed on `cran-fixes-2026-12-06`.

## Needs your decision

1. **Version in `DESCRIPTION` (blocking):** currently `0.2.0.9006` (flagged
   by `R CMD check --as-cran` as `Version contains large components`).
   `tidygenclust` is not yet on CRAN (`available.packages()` returned `NA`).
   - *Suggestion:* set `Version: 0.3.0` (as you indicated, since `main`
     already holds `0.2.0`).
2. **`NEWS.md` top heading (blocking):** currently
   `# tidygenclust (development version)`.
   - *Suggestion:* rename to `# tidygenclust 0.3.0`. Optionally consolidate
     the four incremental `gt_radmix()` speed-up bullets (`0.2.0.9003`–
     `0.2.0.9006`) into one or two concise user-facing bullets, and group
     items under `## New features and changes` and `## Bug fixes`.
3. **`cran-comments.md` (decision):** exists and is listed in
   `.Rbuildignore`, but still reports the 28 November `0.2.0` check runs
   (Ubuntu 24.04 / R 4.6.2).
   - *Suggestion:* update after running the remote checks (R-hub,
     win-builder, mac-builder) on `0.3.0`.
4. **Syncing `main` and `dev` before release:** `main` has one automated
   commit not in `dev` (`a910578 Update conda snapshot`, adding
   `inst/env_snapshots/ctidygenclust_linux_20261201.yml`), and
   `origin/cran_submission` still points to the earlier `0.2.0` check run
   (`3a3b88c`).
   - *Suggestion:* reconcile `a910578` when merging `dev` into `main` for
     `0.3.0`, and force-update or recreate `cran_submission` when launching
     R-hub checks.
5. **Non-blocking observations (optional):**
   - There is no `tests/spelling.R` and no `inst/WORDLIST`.
   - `DESCRIPTION` has no `Language` field (defaults to `en-US` and uses US
     spelling: `summarize`, `visualize`), while Rd files, vignettes and
     `NEWS.md` use British spelling (`analyse`, `centre`, `colour`,
     `randomised`, `visualise`, etc.).
   - `R/dataset_docs.R:1` titles `capeverde_pops` as `"Population membership
     for the Capeverde dataset"` whereas the body writes `"Cape Verde"`.
   - `data/capeverde_pops.rda` is 230 bytes (`bzip2`); `tools::resaveRdaFiles()`
     shrinks it by 62 bytes to 168 bytes (`gzip`), though `R CMD check` passes
     as-is.

## Ignored false positives

- **URLs:** none (0 issues reported by `check_urls(".")`).
- **Missing `@examples` on internal pages:** `gt_radmix_data.Rd` and
  `pipe.Rd` do not have `\examples`, and both carry `\keyword{internal}`
  (`gt_radmix_data()` is an exported developer-only S3 generic; `%>%` is
  re-exported from `dplyr`). All 12 non-internal function pages have both
  `@returns` and `@examples`.
- **Non-ASCII characters:** `R/gt_clumppling.R:111` contains `A. Mäki-Tanila`
  in a roxygen `@references` comment (not in R code strings), and `NEWS.md`
  contains UTF-8 en-dashes. The PDF manual built with no LaTeX errors.
- **Accepted `R CMD check` NOTEs / INFO (for `cran-comments.md`):**
  - `New submission`:
    > `* This is a new submission.`
  - `Possibly misspelled words in DESCRIPTION: natively (58:62), pseudohaploid (59:16)`:
    > `* Possibly misspelled words in DESCRIPTION: 'natively' and 'pseudohaploid' are correct ('pseudohaploid' is a term of population genetics: one allele sampled at each locus of low-coverage genomes).`
  - `checking installed package size ... INFO: installed size is 16.0Mb (libs 14.3Mb)`:
    expected for compiled C++ code built with debug symbols (`-g -O2`); only
    needs a line in `cran-comments.md` if a CRAN / remote platform flags it
    as a NOTE.
- **Local environment NOTEs (not package issues):**
  - `checking compilation flags used`: `'-mno-omit-leaf-frame-pointer'` comes
    from Ubuntu 26.04's `/etc/R/Makeconf`, not `src/Makevars`.
  - `checking HTML version of manual`: skipped HTML validation (`tidy` not
    installed) and math rendering (`V8` not installed) on `laptopX1gen14`;
    these run on GitHub Actions, R-hub and CRAN.

## Commands to re-run

After updating `Version` to `0.3.0`, updating the `NEWS.md` heading and
merging into the release branch:

```r
devtools::document(".")
source("~/.gemini/config/plugins/claude-jobs/skills/submit-to-cran/scripts/doc_checks.R")
source("~/.gemini/config/plugins/claude-jobs/skills/submit-to-cran/scripts/url_checks.R")
check_returns_in_documentation(".", skip_internal = TRUE)
check_examples_in_documentation(".", skip_internal = TRUE)
check_urls(".")
devtools::check(".", remote = TRUE, manual = TRUE)
```

Once that check is clean (only accepted NOTEs), proceed to Step 9 remote
checks (R-hub `linux`, `m1-san`, `macos-arm64`, `windows`; win-builder
`devtools::check_win_devel()`; mac-builder `devtools::check_mac_release()`),
update `cran-comments.md`, and submit with `devtools::submit_cran()`.
