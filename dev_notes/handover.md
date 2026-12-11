# tidygenclust: handover

Updated 2026-12-11. `0.3.0` is prepared and merged to `dev` and `main`
after passing local `--as-cran`, R-hub (`linux`, `m1-san`, `macos-arm64`,
`windows`), mac-builder (R 4.6.1 Patched) and win-builder (R-devel) checks
(`dev_notes/cran_checks_2026-12-06.md`). Ready for Andrea to run
`devtools::submit_cran()` from `main`. In addition, four post-`0.3.0`
branches integrating `admixer`'s speed-ups and diagnostics (`radmix_qn_damp`
→ `radmix_hess_f32` → `radmix_nconv` → `radmix_evaladmix`, `0.3.0.9001`–
`0.3.0.9004`) are implemented, benchmarked on `manica01`, stacked cleanly
off `dev`, and verified (4,190 PASS / 0 FAIL / 0 WARN, `R CMD check` clean,
and end-to-end `tidypopgl::gl_tbl` verified on `manica01`). The overnight
benchmark of the whole stack against `0.3.0` (8 Dec,
`radmix_stack_bench_2026-12.md`) gives 0.71-0.91 of the time at K = 8-20
on called genotypes, 1-2% slower at K <= 5, and no change on simulated
likelihoods at K = 5. `summary.md` first. History is in `progress.md`; designs are in the topic documents
listed in `README.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `radmix_qn_damp` | PR 1 (#69) (`0.3.0.9001`): 2× damped QN retries, `GL_CURV_FLOOR = 0.0`, KKT check | `dev` (`f212f22`, `0.3.0.9000`, #68, merged in as `9d91990`) | yes | PR open | no |
| `radmix_hess_f32` | PR 2 (#70) (`0.3.0.9002`): `6x16` float Hessians for called genotypes (`K >= 8`) | `radmix_qn_damp` | yes | PR open | no |
| `radmix_nconv` | PR 3 (#71) (`0.3.0.9003`): `n_conv`/`conv_tol`, `gt_admix_conv()`, shared `radmix_lsap.h`; also `gt_admix_conv()` in `_pkgdown.yml` and its example on the anolis data (9 Dec) | `radmix_hess_f32` | yes | PR open | no |
| `radmix_evaladmix` | PR 4 (#72) (`0.3.0.9004`): `gt_evaladmix()` + `print`/`summary`/`tidy`/`autoplot`; examples on the anolis data, `_pkgdown.yml`, a vignette section, the article `vignettes/articles/evaladmix.Rmd` (HGDP), a fix of the bar plot of `autoplot()` (9 Dec); `radmix_nconv` merged in (`0d52e0f`, not rebased); also the stack benchmark notes (`dev_notes/` only) | `radmix_nconv` | yes | PR open | no |
| `evaladmix_adjusted_ld` | PR 5 (#73) (`0.3.0.9005`): the evalAdmix article prunes the HGDP on r^2 adjusted for structure (`loci_ld_clump(pca =)`, tidypopgen PR #284), all its results rerun; a paragraph in the vignette (not run); 11 Dec | `radmix_evaladmix` | yes | draft PR #73 (merge after tidypopgen #284) | no |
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

### 0. **P1** [andrea] submit `0.3.0` to CRAN from `main`; [review] the 4 stacked `admixer` PRs to `dev`

- From a clean checkout of `main` (`Version: 0.3.0`, `NEWS.md` heading
  `# tidygenclust 0.3.0`, `cran-comments.md` updated), run
  `devtools::submit_cran()` (or `devtools::release()`) and confirm the
  CRAN email.
- Open and merge the 4 stacked post-`0.3.0` branches into `dev` in
  order (`radmix_qn_damp` → `radmix_hess_f32` → `radmix_nconv` →
  `radmix_evaladmix`, versions `0.3.0.9001`–`0.3.0.9004`), either right
  away (since `main` is independent) or after CRAN acceptance. They were
  pushed on 11 Dec with `dev` (`0.3.0.9000`) merged in at the bottom and
  up through the stack (merges, no rebase), and opened as #69-#72 (11
  Dec, Andrea asked), each based on the one before: merge them in order;
  GitHub retargets the next PR to `dev` when its base branch is deleted. Once merged,
  remove local worktrees `~/project_temp/claude/tidygenclust/wt_*` and
  `admixer_ref` on `laptopX1gen14`.
- PR 4 also adds the article `vignettes/articles/evaladmix.Rmd` (9 Dec).
  Its first part runs live from `data/evaladmix/hgdp_subset.bed` (about
  40 s); its second part reads the stored results in `data/evaladmix/`
  (`hgdp_*.csv`, `hgdp_eval_k5.rds`, `hgdp_eval_k10.rds`). To regenerate
  them (PR 5, `evaladmix_adjusted_ld`), run `Rscript code/evaladmix_data.R`
  (downloads the HGDP, PCA, adjusted clumping, about 1 min; needs
  tidypopgen >= 1.1.0.9028, i.e. #284), then `Rscript code/evaladmix_hgdp.R`,
  from `vignettes/articles` (7 min on 8 P-cores of manica01;
  `EVALADMIX_CORES` sets the cores). The fits use `n_conv = 3` (up to 20
  runs per K). Check the article in the pkgdown build of the PR.
- PR 5 (`evaladmix_adjusted_ld`, draft #73) goes after PR 4, once tidypopgen
  #284 is merged: its stored results were computed with the #284 build
  (`1.1.0.9028`). The review fixes, pushed to #284 on 11 Dec (8 commits up
  to `a655ceff`), do not change them: on the HGDP the loci kept by the
  article's clumping are identical (144,729), with `"keep"` and
  `"remove"` alike.
- After CRAN acceptance: tag the release (`usethis::use_github_release()`),
  delete remote branches `cran_submission` and `cran_submission_0.3.0`.

### 1. **P2** [desktop] sanitizers at scale (after the submission)

- See the Desktop queue below.

### 2. **P2** [desktop] follow-up of the stack benchmark: more seeds, harder likelihoods

- See the Desktop queue below. Done when the hit rates of A and B on the
  multimodal cases are known (20 seeds), and the gain of the damping on
  likelihoods is confirmed or ruled out on fits that stall; then update
  `radmix_stack_bench_2026-12.md` ("Open questions").

### 3. **P3** [decide] the end-of-fit KKT check: always on, or only with `verbose = TRUE`?

- It is one extra pass at the end of a full-data fit (`kkt_residual()`,
  `src/radmix_fit.cpp`), 1-2% at K <= 5 when nothing is rejected (0.07 s
  of a 4.6 s fit), and its values (in the log with `verbose = TRUE`, and
  `kkt` of the internal fit) have no threshold yet. Recommendation: keep it always on (cheap, and it makes stalled
  fits visible); give it a scale in the docs once the follow-up shows
  what values stalled fits give.

### 4. **P3** [claude] move `gt_admixture()` into tidygenclust (Phase 2)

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

### 5. **P3** [decide] the open findings of the clean-up

- `cleanup_2026-12.md`, section 6, "Decision needed": the `chunk` default
  of `gt_fastmixture()` (8192, fastmixture's is 4096); the order of EM
  priming in projections; the unread best/major pair summaries of
  clumppling; the growth of `inst/env_snapshots/`; `Inf` and tiny values
  of `tidygenclust.radmix_chunk_mb`.

### 6. **P3** [cleanup] the article's data and the stack benchmark on manica01

- `~/project_temp/claude/tidygenclust/stream/` (about 75 GB: builds,
  benchmark data, the article's `mid/` and `large/`): delete when Andrea
  no longer needs them.
- `~/project_temp/claude/tidygenclust/bench_stack/` (4.8 GB: `data/` 4.0
  GB, `libs/` 334 MB, `src/` 410 MB, `results/` 13 MB): keep for the
  follow-up (task 2), then delete.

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
- **P2** follow-up of the stack benchmark (about 2 h on 8 P-cores; work
  folder `~/project_temp/claude/tidygenclust/bench_stack/`, which still
  has the builds A, B, C, the data and the scripts; source of the scripts
  in `dev_notes/radmix_stack_bench_2026-12/` on `radmix_evaladmix`):
  - add a phase `seeds20` to `bench.sh`: A and B, seeds 6-25 (`case_runs
    ... 0`, no repeat), 8P: HGDP K = 20, AADR sub K = 5 and 8, EUR K = 12
    and 16 (about 70 min);
  - rebuild the hard likelihood suite of 7 Dec with the script in
    `radmix_gl_simulations.md` (true K = 3, 400 x 50,000, depths 0.5, 1,
    2, 4 and mixed; it needs `tests/testthat/helper-radmix-data.R`) and
    add a phase `glhard`: A and B, K = 5, `complete` and `observed`,
    seeds 1-10 (about 200 fits of about 5-10 s, about 30 min); compare
    hits and expected time to the best, since these fits end in
    different optima;
  - run with `run_desktop.sh` (`PHASES="seeds20 glhard"`, a new
    `NO_START_AFTER`), then `summarise.R`, copy `results/` into the
    notes folder and update the report.
- On manica01, `~/project_temp/claude/tidygenclust/stream/`
  holds the builds (`work/`), the 1.5 GB benchmark data (`data/`), the
  article's data (`mid/`, 6 GB; `large/`, 62 GB) and the driver: delete
  them once the article is final. (`admixer_bench/` was already deleted on
  7 Dec 2026.)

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
- From fastmixture2 (laptop comparison of 8 Dec, `radmix_stack_bench_2026-12.md`):
  its SVD start takes 4 s against about 9 s for `init = "svd"` on the HGDP
  at K = 10 (4 cores): it runs the SVD and ALS on 50,000 loci and refines
  on that subset before the full fit. From random starts there is nothing
  to gain: from the same start both programs reach the same optimum in
  the same time (15 starts). Open: do the 5 EM steps of a random start
  change which optimum it reaches (`n_em_iter = 0` against 5, same seeds)?
- tidypopgen's `autoplot.gt_admix(type = "cv")` plots every run, so a
  `gt_radmix()` fit with `n_conv` and `crossval = TRUE` (cross-validation
  only for the best run, `NA` for the others) gives "Removed rows"
  warnings; the evalAdmix article draws the plot itself. Fix in tidypopgen
  (drop `NA`s), or decide that the method should show the best run only.
- The article "Benchmarking gt_radmix()" still uses the HGDP clumped on
  unadjusted r^2 (`admixture_benchmark_data.R`); switch it to the adjusted
  pruning later, with all its timings rerun (Andrea, 10 Dec: not now).
- The vignette shows the adjusted pruning of the anolis SNPs without
  running it; run it once a tidypopgen release with `pca` is on CRAN
  (require that version), and update the numbers downstream.
- Speed leads in `radmix_performance.md` ("Leads not pursued yet"):
  `-march=native` gap (~1–2%), admixer's mini-batch warm-up (benchmark-gated).
- Genotype likelihoods: an EM-based PCA (PCAngsd's iterations) for the
  SVD start; `loglik()` of
  likelihoods runs in baseline code (only used after a rejected
  quasi-Newton step, by verbose EM priming and by the SVD start).
- Move the notes still in `data-raw/radmix/` (`Notes_to_do`, `gl/REPORT.md`)
  into `dev_notes/`.
- Hot-path leads from the clean-up (need benchmarks):
  `cleanup_2026-12.md`, section 6, "Hot paths".
