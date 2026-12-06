# tidygenclust: handover

Updated 2026-12-06. PR #58 (`cleanup`, 0.2.0.9002), PR #60 (`qp_bpp_avx`,
0.2.0.9003: BPP Cholesky + AVX2 upper-triangle QP solver), PR #61
(`pair_montgomery`, 0.2.0.9004: Pair-Montgomery batch inversion in
`slice_coef()`), PR #62 (`qp_reg_block`, 0.2.0.9005: zero-spill 2-locus
register-blocked `qp = Q * P`), and `hess_opt` (0.2.0.9006: hoisted P-side
`qq`, SIMD `hess_buffer()`, multiversioned 2-locus `loglik()`, and
zero-padding `6x8` `hess_block()`, 9–14% faster at K = 10–20 on P/mixed
cores and 4–5% on E-cores, bit-identical `Q`/`P`) are merged into `dev`.
0.2.0 is still on `main`, prepared for CRAN (checks of 28 Nov). `summary.md` first. History is in
`progress.md`; designs are in the topic documents listed in `README.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `benchmark-fastmixture2` | updated HGDP benchmark numbers on `manica01` (`0.2.0.9006`) + `fastmixture2` `2.3.0` | `dev` (27e5fdb) | yes | PR open to `dev` |
| `cleanup` | the clean-up before CRAN (PR #58) | `dev` (c564864) | yes | yes (#58): delete |
| `cleanup_radmix_r`, `cleanup_radmix_kernels`, `cleanup_radmix_solvers`, `cleanup_clumppling`, `cleanup_tools` | the clean-up by area (merged into `cleanup` with merge commits, so their hashes stay in its history) | `dev` (c564864) | no | into `cleanup`; delete once the PR merges |
| `svd_shrinkage` | `svd_scores` (#57) | `dev` | yes | yes (#57): delete, local and origin |
| `hgdp_plots` | Eirlys's HGDP plotting script (Jan 2025); `dev` has her later version (June 2025) | old `dev` | yes | no: kept until some runs are redone (Andrea, 28 Nov) |
| `cran_submission` | `main` at the R-hub run (rhub_check needs a branch) | `main` | yes | delete after the submission |
| `windows` | Ondra's experimental Windows support through WSL2 (`R/wsl_backend.R`, `vignettes/windows.Rmd`, a CI workflow, tests; Oct 2026); its adamixture commits are in `dev` (#30) | `dev` (June) | yes | no PR |

The worktrees of the five area branches and of `cleanup` are in
`/media/andrea/annex/tmp/claude/tidygenclust/` (laptopX1), with the
helpers of the clean-up (`desk.sh`, `run_suite.sh`, `identity_run.R`,
`identity_compare.R`, `roxy_doc.R`, the briefs of the agents).

## Next tasks

### 0. **P2** [review] PR #58 (`cleanup`): the clean-up before CRAN

- Read `cleanup_2026-12.md`: section 4 lists the changes of behaviour (the
  five fixes), section 5 every commit with a box to tick.
- Done when: CI green and Andrea merges (merge commit or squash: the area
  branches are merged with merge commits, so a merge keeps their hashes).
  Then delete the five `cleanup_*` branches and their worktrees
  (`git worktree remove`), `svd_shrinkage` (local and origin), and
  `~/project_temp/claude/tidygenclust/cleanup/` on manica01 (1.1 GB).

### 1. **P2** [decide] which version goes to CRAN

- 0.2.0 on `main` was prepared and checked on 28 Nov (win-builder, R-hub,
  `cran-comments.md`). `dev` now has `init = "svd_block"`, `svd_scores`
  and the clean-up (its documentation is clearer and five small bugs are
  fixed). Options: submit 0.2.0 from `main` as prepared; or bring `dev`
  to `main` as 0.3.0 (NEWS, remote checks again: win-builder, R-hub, the
  m1-san run). Recommendation: 0.3.0 from `dev`, since the clean-up is
  what CRAN reviewers read.
- Then `devtools::submit_cran()` from `main`; after acceptance tag the
  release, delete `cran_submission`, and bump `dev`.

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
