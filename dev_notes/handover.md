# tidygenclust: handover

Updated 2026-12-06. `0.3.0` is prepared and merged to `dev` and `main`
after passing local `--as-cran`, R-hub (`linux`, `m1-san`, `macos-arm64`,
`windows`), mac-builder (R 4.6.1 Patched) and win-builder (R-devel) checks
(`dev_notes/cran_checks_2026-12-06.md`). Includes PR #58 (`cleanup`),
PRs #60–#63 (`gt_radmix()` speed-ups), and PR #64
(`benchmark-fastmixture2`). Ready for Andrea to run
`devtools::submit_cran()` from `main`. `summary.md` first. History is in
`progress.md`; designs are in the topic documents listed in `README.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `cran_submission_0.3.0` | `0.3.0` commit (`a46d833`) for R-hub run `47696402849` | `dev` (27e5fdb) | yes | delete after CRAN acceptance |
| `cran_submission` | earlier `0.2.0` R-hub run (`3a3b88c`) | `main` | yes | delete after CRAN acceptance |
| `benchmark-fastmixture2` | updated HGDP benchmark numbers on `manica01` (`0.2.0.9006`) + `fastmixture2` `2.3.0` | `dev` (27e5fdb) | yes | yes (#64): delete |
| `cleanup`, `cleanup_*` | the clean-up before CRAN (PR #58) | `dev` (c564864) | `cleanup` | yes (#58): delete (worktrees on laptopX1) |
| `svd_shrinkage` | `svd_scores` (#57) | `dev` | yes | yes (#57): delete, local and origin |
| `hgdp_plots` | Eirlys's HGDP plotting script (Jan 2025); `dev` has her later version (June 2025) | old `dev` | yes | no: kept until some runs are redone (Andrea, 28 Nov) |
| `windows` | Ondra's experimental Windows support through WSL2 (`R/wsl_backend.R`, `vignettes/windows.Rmd`, a CI workflow, tests; Oct 2026); its adamixture commits are in `dev` (#30) | `dev` (June) | yes | no PR |

The worktrees of the five area branches and of `cleanup` are in
`/media/andrea/annex/tmp/claude/tidygenclust/` (laptopX1), with the
helpers of the clean-up (`desk.sh`, `run_suite.sh`, `identity_run.R`,
`identity_compare.R`, `roxy_doc.R`, the briefs of the agents).

## Next tasks

### 0. **P1** [andrea] submit `0.3.0` to CRAN from `main`

- From a clean checkout of `main` (`Version: 0.3.0`, `NEWS.md` heading
  `# tidygenclust 0.3.0`, `cran-comments.md` updated), run
  `devtools::submit_cran()` (or `devtools::release()`) and confirm the
  CRAN email.
- After acceptance: tag the release (`usethis::use_github_release()`),
  delete remote branches `cran_submission` and `cran_submission_0.3.0`,
  and bump `dev` to a development version (`usethis::use_dev_version()`).

### 1. **P2** [desktop] sanitizers at scale (after the submission)

- See the Desktop queue below.

### 2. **P3** [claude] move `gt_admixture()` into tidygenclust (Phase 2)

- Read `admixture_move.md`. First, in tidypopgen, export a helper for the
  autosome filter (`.gt_autosomes_only()`), and rewrite `.group_of_rows()`
  in tidygenclust. Then copy `gt_admixture()` and `admixture_loci_order()`
  (tidypopgen `R/gt_admixture.R`) and their tests into tidygenclust, drop
  the re-export, and require that tidypopgen version. In `_pkgdown.yml`,
  replace `tidypopgen::gt_admixture` by `gt_admixture`. Done when a
  tidygenclust release carries its own copy; only then does tidypopgen
  deprecate its copy (`deprecate_warn()`, code kept, no forwarding).
- Settle on the way: autosomes only in `gt_radmix()` too, and one behaviour
  for several grouping variables.

### 3. **P3** [decide] the open findings of the clean-up

- `cleanup_2026-12.md`, section 6, "Decision needed": the `chunk` default
  of `gt_fastmixture()` (8192, fastmixture's is 4096); the order of EM
  priming in projections; the unread best/major pair summaries of
  clumppling; the growth of `inst/env_snapshots/`; `Inf` and tiny values
  of `tidygenclust.radmix_chunk_mb`.

### 4. **P3** [cleanup] the article's data on manica01

- `~/project_temp/claude/tidygenclust/stream/` (about 75 GB: builds,
  benchmark data, the article's `mid/` and `large/`): delete when Andrea
  no longer needs them.

## Desktop queue

- **P2** sanitizers at scale (after the submission; Andrea, 28 Nov):
  build `dev` with GCC ASan + UBSan (`-O1 -g -fsanitize=address,undefined`,
  in a separate library, `LD_PRELOAD` of libasan) and run, unattended,
  fits of about 2,000 individuals x 50,000 loci (simulated with
  `tidypopgen::gt_simulate_bn()`), K = 2-12, 1 and 8 threads: forced
  streaming and small chunks (`tidygenclust.radmix_stream`,
  `tidygenclust.radmix_chunk_mb`), cross-validation, supervised fits, SVD
  starts, and genotype likelihoods through tidypopgl's source. Then
  valgrind memcheck on a few small single-threaded fits (uninitialised
  reads). Skip ThreadSanitizer (false positives with libgomp). About 2-3
  h on 8 cores; report every sanitizer message with its stack. R-hub's
  m1-san and a local GCC UBSan run (28 Nov) only covered the small test
  data.
- **P3** [desktop] benchmark `dev_notes/radmix_qn_retry/qn3_ret1.patch`
  (damped midpoint retry `0.5 * (x_qn + x2)` on rejected QN steps) against
  `dev` on genotype likelihoods (`gl_tibble` across depths 0.5x–4x,
  `gl_curvature = "complete"` and `"observed"`, K = 2–8, multiple seeds,
  checking speed and log-likelihood / mode quality; see
  `dev_notes/radmix_qn_retry/README.md`).
- On manica01, `~/project_temp/claude/tidygenclust/stream/`
  holds the builds (`work/`), the 1.5 GB benchmark data (`data/`), the
  article's data (`mid/`, 6 GB; `large/`, 62 GB) and the driver: delete
  them once the article is final.

## Backlog

- The chunk size of the Q side in memory at large K (10, 20): 16 against
  64 MB on 10,000 x 150,000 (`radmix_streaming.md`, "Chunks in memory").
- A real hard disk or a cluster file system for streaming (manica01's
  disks are not mounted; the throttle caps throughput, not latency).
- Under covr, `-fprofile-update=single` might make the multithreaded tests
  fast enough not to skip (`covr_timing_2026-11.md`, "Open questions").
- Make PR runs fail on Codecov upload errors:
  `fail_ci_if_error: ${{ github.event_name != 'pull_request' ||
  secrets.CODECOV_TOKEN != '' }}` (the current expression gives the token,
  not `true`, so PRs hid the deactivated repository).

- The vignette's comparison of P as code (tidypopgen PR #211 is merged).
- P as a matrix (`gt_radmix()`) or a data.frame (`gt_admixture()`):
  decide.
- Bootstrap standard errors, as ADMIXTURE's `-B`.
- Speed leads in `radmix_performance.md` ("Leads not pursued yet"):
  `-march=native` gap, `-O3`, admixer's damped retries, single-precision
  Hessians for K >= 8.
- Genotype likelihoods: an EM-based PCA (PCAngsd's iterations) for the
  SVD start; `loglik()` of
  likelihoods runs in baseline code (only used after a rejected
  quasi-Newton step, by verbose EM priming and by the SVD start).
- Move the notes still in `data-raw/radmix/` (`Notes_to_do`, `gl/REPORT.md`)
  into `dev_notes/`.
- Hot-path leads from the clean-up (need benchmarks):
  `cleanup_2026-12.md`, section 6, "Hot paths".
