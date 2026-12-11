# tidygenclust: progress

The log of major activity, newest first. Never rewrite old entries: add a
correction as a new entry. Earlier history (before 15 Nov 2026) is in the
comments of dramanica/claude_jobs#3 (radmix) and #12 (genotype
likelihoods), and in `radmix_performance.md`.

## 2026-12-11 (laptopX1gen14): stack pushed; review fixes on tidypopgen #284

- **Pushed (Andrea asked):** `dev` (`0.3.0.9000`) merged into `radmix_qn_damp` (`9d91990`; conflicts only on `Version` and the NEWS heading, each branch keeps its version), then each branch into the next (`4a22659`, `263fc32`, `c17dcbe`, `c631ebf`); all five branches pushed with upstream tracking. Then (Andrea asked) opened as stacked PRs #69 → #70 → #71 → #72, each based on the one before, and draft #73 (waits for tidypopgen #284).
- **CI fixes:** the KKT test compared the fused kernel with the R reference to 1e-12, which holds bit for bit only in GCC's AVX2 build on Linux (7e-12 apart without the AVX2 clones, reproduced with `-DRADMIX_NO_MULTIVERSION`): tolerance 1e-7 (`230ff00`); lint: reference Newton steps moved to `helper-radmix-reference.R` (`2562ccc`), `tibble::as_tibble()` in the article (`bd5caec`); merged up the stack. All checks green on #69-#73. Locally `lint_package()` also reports functions new in the stack: an artefact of linting against the installed 0.3.0.
- **tidypopgen #284 (Andrea asked to fix the review's findings directly):** 8 commits on `admix_prune` (`41aeded1`..`b93e0c71`, plus dev_notes `a655ceff`): `int64_t` centring, pseudo-inverse fallback with iterative refinement, unestimable loci remove themselves with `"remove"`, pseudohaploid small-chromosome test, memory claims, where the PCs come from. Verified by a separate agent; HGDP kept loci identical to the PR head; PR description updated. Details in tidypopgen's `dev_notes/progress.md` and claude_jobs#5.

## 2026-12-11 (laptopX1gen14 + manica01): review of tidypopgen #284, adjusted LD pruning in the article and vignette

- **Review of tidypopgen #284 (Andrea asked; ancestry-adjusted r^2 in `loci_ld_prune()`/`loci_ld_clump()`, `pca`, `n_pca`):** sound. On the HGDP (1,043 x 642,794), the kernel matches `lm.fit` + `cor` to 1e-15 (complete pairs) and 4e-9 (with missing genotypes); r^2 > 0.05 between loci > 5 Mb apart drops from 2.1% to 0; identical on 1 and 16 cores; full test suite passes (10 `gt_admixture` errors are manica01's set-up). To fix in the PR (all confirmed): `insufficient = "remove"` makes an unestimable locus remove its neighbours; no QR fallback (rank-deficient subsets, e.g. near-hard Q with a locus missing in one population, are unestimable); `__int128` gives a `-pedantic` WARNING on CRAN; an untested fix of the `pca = NULL` pseudohaploid clumping on small chromosomes; memory claims. Not posted on the PR yet (Andrea to decide).
- **Article (PR 5, `evaladmix_adjusted_ld`, `ade1d71`):** `code/evaladmix_data.R` now prepares the whole HGDP: PCA of all filtered loci (10 PCs, all population structure), clumping r^2 0.1 / 50 loci on adjusted r^2: 144,729 loci (130,700 unadjusted), kept evenly across F_ST. All results rerun on manica01 (fits 6.1 min); interpretation holds, numbers updated.
- **Vignette (`f7910d5`):** a paragraph and a chunk not run (anolis: 2,584 of 3,249 SNPs kept); live pruning waits for tidypopgen on CRAN. Bump `0.3.0.9005` (`cf283a3`).

## 2026-12-11 (laptopX1gen14): `dev` brought up to date with `main`, `0.3.0.9000`

- **Done (Andrea asked):** PR #68 merges `main` into `dev` (the release merges and the conda snapshot `ctidygenclust_linux_20261201.yml`, the only file that differed) and bumps to `0.3.0.9000` with a development-version NEWS heading. CI green (9 checks); merged with a merge commit (`f212f22`), so `main` is an ancestor of `dev`. Branch `merge_main_0.3.0` deleted.
- The four stacked `admixer` branches still start from `391ec8a`: merge `dev` into `radmix_qn_damp` before pushing.
- Watching tidypopgen for Andrea's admixture-aware pruning PR (review it, then switch the vignettes and articles to it, except the benchmark article, which keeps its data for now: Andrea, 10 Dec).

## 2026-12-10 (laptopX1gen14 + manica01): evalAdmix attribution and good practice

- **Attribution (Andrea asked):** the C++ engine is from admixer (MIT, credited in the source, `inst/COPYRIGHTS` and `DESCRIPTION`); nothing comes from the evalAdmix repository (`autoplot()` follows the design of `plotCorRes()`, credited in its help). The citation of van Waaij et al. (2023) was wrong ("Song S", issue 1; Crossref: Li S, 225(2)) in the help, the vignette and the article: fixed, and the help now asks users to cite both papers (`0ab5b05`).
- **Good practice (Andrea asked; sources: Garcia-Erill & Albrechtsen 2020 via Wiley full text, and the popgenDK `TUTORIAL_GUIDE.md` and ADMIXTURE/evalAdmix tutorials, July 2026; the evalAdmix wiki on popgen.dk was unreachable):** K is not chosen by cross-validation; several seeds per K with a convergence check; residuals as a lower bound to K, CV an upper one; no threshold; means can hide misfit; relatives removed first (H952); ~35 individuals per population; narrower `max_z`; Lawson et al. (2018).
- **Done (Andrea decided):** the vignette treats CV as a diagnostic and checks convergence (at K = 4 the run at a poorer optimum has a *lower* CV than the better runs), and uses `gt_pca()` (`20b079d`); the article uses `n_conv = 3` in both parts and the advice above, links the popgenDK tutorials, and mentions ancestry-aware LD pruning only as an option (Andrea: not strongly) (`636c14f`). HGDP rerun on manica01 with `n_conv = 3`, up to 20 runs: 7 min, same best optima as with 3 runs, but K = 6, 8, 9, 10 needed 5, 4, 6, 7 runs.
- **Found:** tidypopgen's `autoplot(type = "cv")` warns on the `NA` CV values of `n_conv` fits (backlog).

## 2026-12-09 (laptopX1gen14 + manica01): worked examples of `gt_evaladmix()`

- **Done (Andrea asked for an example on a bigger dataset):** on `radmix_nconv`, `gt_admix_conv()` added to `_pkgdown.yml` (pkgdown on CI would have failed) and its example moved from `pop_a` to the anolis data; `radmix_nconv` merged into `radmix_evaladmix` (`0d52e0f`, a merge rather than a rebase, so as not to rewrite another session's commits); there, `gt_evaladmix()` and its methods added to `_pkgdown.yml`, all their examples on the anolis data grouped by `pop` (about 1 s each), a vignette section, and a NEWS mention.
- **New article** `vignettes/articles/evaladmix.Rmd`, built like Garcia-Erill & Albrechtsen (2020): six HGDP populations (162 x 10,000 loci, stored as a 0.7 MB bed) run live at K = 3-5 (Maya misfit at K = 3, Mozabite at K = 4, relatives at about 0.5 at every K; CV picks K = 4); the whole HGDP at K = 2-10 with 3 runs (8 min on 8 P-cores of manica01) from stored results: CV still falling at K = 10, poorer optima at K = 6, 8, 9, 10, heatmaps at K = 5 and 10, misfit by region, PCA within America and Oceania. Scripts `code/evaladmix_data.R` and `code/evaladmix_hgdp.R`; a second run of the HGDP script (after the switch to `gt_pca()`) gave identical fits and summaries. Stored data 2.3 MB; the article renders in 46 s without `data/hgdp` (`a681fbb`). `R CMD check --as-cran`: 0 errors, 0 warnings, 3 NOTEs (dev version, local compiler flag, no HTML tidy).
- **Fix:** `autoplot(with_barplot = TRUE)` dropped a bar whose proportions summed to just over 1 (limits now set in `coord_cartesian()`), with a test (`7fc2e96`).
- **Decisions (Andrea):** a new article, not part of the benchmark article; HGDP, small subset plus the whole panel; no KING on the HGDP (relatedness across 54 populations is not informative, and the paper used relateAdmix only on its subset); replace the `pop_a` examples.

## 2026-12-08 (laptopX1gen14): the stack against fastmixture2, HGDP K = 10

- **Done:** quick timed comparison on the laptop's 4 P-cores (Andrea asked; laptop timings indicative): 0.3.0, the stack (0.3.0.9004) and fastmixture2 2.3.0, 5 random and 3 SVD starts, alternated, seed 1 repeated.
- **Result:** random starts, median wall 29.1 / 20.3 / 19.9 s, but fastmixture2 reached the best optimum from 5 of 5 starts against 3 of 5 for both builds, so its expected time to the best is 20.6 s against 44.5 (0.3.0) and 36.5 (stack); SVD starts 18.1 / 17.2 / 12.6 s, all at the best: `gt_radmix()`'s SVD start takes about 9 s against fastmixture2's 4 s, the iterations take the same time.
- **Docs:** `radmix_stack_bench_2026-12.md` ("Against fastmixture2"), scripts and results in `radmix_stack_bench_2026-12/laptop_fm2/`. Local commit on `radmix_evaladmix`.
- **Then (Andrea asked why):** both programs fitted from the same 15 starts (fastmixture2's 10 raw random starts, `gt_radmix()`'s 5 after EM priming) end at the same optimum every time, in the same time (B/F 0.98 and 1.02): the 5/5 against 3/5 was the luck of the starts. Section "Why fastmixture2 looked faster", scripts in `laptop_fm2/starts/`.

## 2026-12-08 (laptopX1gen14 + manica01): benchmark of the admixer stack against 0.3.0

- **Done:** 309 whole `gt_radmix()` fits, unattended on manica01 (7 Dec 22:18 to 8 Dec 00:44, none failed): A = `dev` 0.3.0, B = `radmix_evaladmix` 0.3.0.9004, C = `radmix_qn_damp` 0.3.0.9001; HGDP K = 3-20, EUR K = 3-16, the AADR set of the Southern Arc article (5,242 x 379,851) and a 1,000 x 100,000 subset, five simulated likelihood sets (K = 5, depths 0.5-4), CV, `svd_block`, 1 core, 8 P-cores, 8 E-cores, 24 cores.
- **Result:** B/A 0.71-0.91 at K = 8-20 on 8 P-cores (median of 5 seeds), 0.46-0.53 on fits where 0.3.0 stalls; 1-2% slower at K <= 5 with nothing rejected (the KKT pass); neutral on the simulated likelihoods (geometric mean 1.01), so the 0.49-0.56 of 7 Dec (harder simulations, not kept) is not reproduced; same optima within seed noise, thread-invariant, same memory.
- **Decisions (Andrea):** our usual cases only, not admixer's benchmark set; keep build C; run overnight.
- **Also:** manica01's disk: trash emptied; `~/git/christiana_bam` and `~/git/adna-notebooks` moved to `data1` (760 GB free on `/`).
- **Docs:** new `radmix_stack_bench_2026-12.md` (scripts and results in `radmix_stack_bench_2026-12/`); `radmix_performance.md`. Commit on the local branch `radmix_evaladmix` (not pushed).

## 2026-12-07 (laptopX1gen14 + manica01): Targeted `admixer` speed & diagnostics integration (4 stacked PRs off `dev`)

- **Done:** following explicit author permission from Anders Albrechtsen
  (`aalbrechtsen/admixer` v0.2.13, MIT), benchmarked QN damping variants,
  `GL_CURV_FLOOR = 0.0`, `n_em_iter = 0`, and single-precision blocked
  Hessians on `manica01` (444 `-O2` runs across HGDP, AADR, and 5 simulated
  `gl_tibble` datasets at 0.5×–4× + mixed coverage, P-cores, E-cores, and
  mixed P+E), and implemented four cleanly stacked branches off `dev`
  (`391ec8a`, `0.3.0`):
  1. `radmix_qn_damp` (`0.3.0.9001`): 2× step-damped QN retries
     (`scale = 1.0, 0.5, 0.25` from `x1`), `GL_CURV_FLOOR = 0.0` for
     `gl_curvature = "observed"`, and fused single-pass first-order KKT
     optimality check (logged in `verbose = TRUE`).
  2. `radmix_hess_f32` (`0.3.0.9002`): single-precision (`float`) `6x16`
     AVX2 FMA register-blocked Hessians for called genotypes with `K >= 8`
     (78 `vfmadd*ps` instructions; gradients, log-likelihoods, QP solves,
     EM, `grad_q()`/`grad_p()`, and all GL fits stay in `double`).
  3. `radmix_nconv` (`0.3.0.9003`): early-stopping multi-start convergence
     testing (`n_conv`, `conv_tol = 0.01`, reusing `n_runs` as cap),
     `conv_table` + `conv_reached`, standalone `gt_admix_conv()`, and shared
     Hungarian solver header `src/radmix_lsap.h`.
  4. `radmix_evaladmix` (`0.3.0.9004`): standalone `gt_evaladmix()`
     implementing the corrected evalAdmix estimator (Garcia-Erill &
     Albrechtsen 2020; van Waaij et al. 2023) for diploid, pseudohaploid,
     mixed ploidy, and genotype likelihoods (`~24 N^2` bytes peak memory,
     OpenMP row-strip parallelism), with `print()`, `summary()`, `tidy()`,
     and `autoplot(..., with_barplot = TRUE)`.
- **Where:** local stacked branches `radmix_qn_damp` → `radmix_hess_f32` →
  `radmix_nconv` → `radmix_evaladmix` (worktrees in
  `~/project_temp/claude/tidygenclust/wt_*` on `laptopX1gen14`; ready to
  push and open PRs to `dev` once Andrea confirms timing with `0.3.0` CRAN).
- **Result:**
  - Benchmarks (`manica01`, `-O2` separate libraries, balanced repeats):
    `scale2` beats `mid1`/`mid2` (`HGDP K=10–15` 0.84–0.95x, `AADR K=8`
    +45 LL, GLs `complete` K=5 0.563x / +195 mean dLL); `scale2 + GL_CURV_FLOOR=0`
    on `observed` GLs K=5 is 0.494x (3.28x faster than `complete` baseline,
    +41 mean dLL); `n_em_iter = 0` regressed LL (-81 on `scale2`), so
    `n_em_iter = 5` kept. `hess_f32` is 0.91–0.94x/pass at K=8, 0.85–0.93x
    at K=10, 0.80x at K=15, 0.76–0.82x at K=20 (0.62–0.70x wall time at
    K=10–20, strictly thread-invariant across 1, 8, 16 threads); stacked
    with `scale2` on `HGDP K=15`, rejections dropped from 14 to 0/33 (5
    damped).
  - Verification on top of stack (`0.3.0.9004`): 0 lints on all touched
    files, `devtools::test()` 4,190 PASS / 0 FAIL / 0 WARN / 4 pre-existing
    skips, `R CMD check` clean, and end-to-end `tidypopgl::gl_tbl` check
    (`gt_radmix(..., n_conv = 2)`, `gt_admix_conv()`, `gt_evaladmix()`,
    `summary()`, `tidy()`, `autoplot(..., with_barplot = TRUE)`) passed on
    `manica01`.
- **Decision:** targeted integration of `admixer`'s best speed and
  diagnostic features into `gt_radmix()` with MIT attribution (`cph` for
  Anders Albrechtsen in `DESCRIPTION`, `inst/COPYRIGHTS`, file headers, and
  roxygen `@references`); keep `n_runs` as the cap for `n_conv` (no
  separate `max_runs`); defer mini-batch warm-up, split-merge `--search`,
  and parental/paired ancestry (Andrea, 7 Dec 2026).
- **Notes changed:** `radmix_performance.md`, `progress.md`, `handover.md`,
  `summary.md`.

## 2026-12-06 (laptopX1gen14): Prepare `0.3.0` for CRAN and run remote checks (`cran-fixes-2026-12-06`)

- **Done:** ran all local pre-submission checks on `dev` (`27e5fdb`:
  `devtools::document()`, spelling, URLs, Rd `@returns`/`@examples`,
  non-ASCII/data/leftover files, `lintr`, `devtools::check(remote = TRUE,
  manual = TRUE)` — 0 errors, 0 warnings, 0 fixable issues), bumped
  `DESCRIPTION` to `0.3.0` and `NEWS.md` heading to `# tidygenclust 0.3.0`,
  re-verified locally, pushed `cran_submission_0.3.0` for R-hub (`linux`,
  `m1-san`, `macos-arm64`, `windows`), ran mac-builder (R 4.6.1 Patched)
  and win-builder (R-devel), updated `cran-comments.md`, and merged into
  `dev` and `main`.
- **Where:** branch `cran-fixes-2026-12-06` (remote check branch
  `cran_submission_0.3.0`), R-hub run `47696402849`.
- **Result:** all four R-hub platforms (`linux`, `m1-san` ASan/UBSan,
  `macos-arm64`, `windows`) and mac-builder returned `Status: OK` (0
  errors, 0 warnings, 0 notes, 0 compiler warnings); win-builder (R-devel)
  returned `Status: 1 NOTE` (`New submission`, `natively`/`pseudohaploid`).
- **Decision:** release `0.3.0` from `dev` to CRAN (Andrea, 6 Dec 2026).
- **Notes changed:** `cran_checks_2026-12-06.md`, `README.md`,
  `progress.md`, `handover.md`, `summary.md`.

## 2026-12-06 (manica01): Update HGDP benchmark article with `0.2.0.9006` and `fastmixture2` (`benchmark-fastmixture2`)

- **Done:** added `fastmixture2` (`v2.3.0`, PyPI wheel) to
  `vignettes/articles/code/admixture_benchmark_cli.sh`, reran the full HGDP
  benchmark (1,043 × 130,943, K = 5, 1–8 P-cores, random and SVD starts,
  with/without 5-fold CV) and `admixture_benchmark_radmix.R` on `manica01`
  using `tidygenclust 0.2.0.9006` (`27e5fdb`, `-O2` build) and
  `tidypopgen 1.1.0`, and updated `vignettes/articles/admixture_benchmark.Rmd`
  (plots, tables, prose, and Thunegard & Meisner 2026 citation) plus
  `admixture_benchmark` and `admixture_benchmark_quick` data.
- **Where:** branch `benchmark-fastmixture2` off `dev` (`27e5fdb`), PR to `dev`.
- **Result:** on 8 P-cores (random start, no CV / with CV): `fastmixture2`
  4.64 s / 12.7 s (130 / 180 MB), `gt_radmix()` R session 4.93 s / 13.0 s
  (CLI 6.07 s / 13.9 s, 560 / 610 MB; down from 5.56 s / 14.7 s in
  `0.1.5.9006`), `ADAMIXTURE` 7.11 s / 21.4 s (180 / 930 MB). SVD starts
  (8 cores, 5 seeds median): `fastmixture2` 3.18 s, `gt_radmix()` 4.48 s,
  `ADAMIXTURE` 5.20 s; all reach the same optimum and CV error (~0.4224).
- **Notes changed:** `progress.md`, `handover.md`, `summary.md`.

## 2026-12-06 (manica01): Hessian & `loglik` micro-optimisations (`hess_opt`)

- **Done:** profiled `dev` (`5e31580`) against `-march=native` and `-O3`
  with `perf` across K = 3, 10, 20 on `hgdp_bench` (1,043 x 130,943): the
  old 11–16% `-march=native` gap had already shrunk to 0.4–2.7% at K <= 10
  and 4.6% at K = 20, pinpointed to repeated strided P-side `qq` (3.0–4.7%),
  scalar Q-side `hess_buffer()` (3.2–4.6%), and uncloned standalone
  `loglik()` (1.5–2.5%), with `hess_block()` taking 28% (K = 10) to 44%
  (K = 20). Implemented four pure-`double` improvements in
  `src/radmix_kernels.cpp`: (1) hoist `qq` precomputation once per
  `p_side()` pass (capped at 64 MB / 8M doubles, contiguous `qi[K]` +
  SIMD); (2) `#pragma omp simd` in `hess_buffer()`; (3) `RADMIX_MULTIVERSION`
  2-locus `loglik_block<GL>` using `slice_qp_pair()`; (4) zero-padding
  `6x8` `hess_block()` via `hess_strip<6, 4, 2, 1>` (12 `ymm` accumulators,
  zero stack spills verified by `objdump`, zero wasted padding pairs for
  any K). Also confirmed we will not borrow ideas from the unpublished
  `admixer` preview (float Hessians, damped QN retries, mini-batch warm-up)
  until it can be properly credited.
- **Where:** branch `hess_opt` off `dev` (`5e31580`), version `0.2.0.9006`.
- **Result:** balanced 3-repeat medians on `manica01`: `0.903x` (`8P K=10`),
  `0.863x` (`8P K=20`), `0.915x` (`4P+4E K=10`), `0.906x` (`8P+8E K=10`),
  `0.863x` (`8P+8E K=20`), `0.955–0.960x` (`8E K=10–20`), neutral at K = 3.
  `Q` and `P` are strictly bit-identical to `dev` (`LL` within 1 ULP from
  per-locus `loglik_block` sums) and strictly thread-invariant (1 vs 8
  threads).
- **Notes changed:** `radmix_performance.md`, `progress.md`, `handover.md`,
  `summary.md`.

## 2026-12-06 (manica01): Zero-spill 2-locus register-blocked `qp` (`qp_reg_block`)

- **Done:** replaced the per-locus `qp[ii] += qk[ii] * pk` loop in
  `slice_geno()` (`src/radmix_kernels.cpp`) with 8-individual (2 `ymm`)
  register-blocked `slice_qp_pair()` (for paired loci in `accum_q_block()`
  and `accum_p_block()`) and `slice_qp_one()` (for single-locus callers).
  Updating each locus in its own 8-wide SIMD loop keeps all four AVX2
  accumulators strictly in `ymm` registers across `k = 0..K-1` (verified
  by `objdump`) and halves `qT` reads across locus pairs. Also screened
  `fast_012` arithmetic genotype decoding (1.01–1.08x slower; GCC did not
  emit `vcvtdq2pd`) and `HESS_BLOCK_MIN_K = 5, 6` (0.959–0.984x on P-cores
  but 1.026–1.042x slower on E-cores); both dropped.
- **Where:** branch `qp_reg_block` off `dev` (`c1de00a`), version
  `0.2.0.9005`.
- **Result:** balanced 3-repeat medians on `manica01`: `0.901x` on
  `1P K=10`, `0.932–0.936x` on `8P K=10–20`, `0.910–0.925x` on mixed
  `4P+4E` / `8P+8E` `K=10`, `0.934x` on `8E K=10`, and `0.953–0.979x` on
  `K=3–5`. Strictly bit-identical (`Q`, `P`, `LL` identical to `dev` and
  across 1 vs 8 threads).
- **Notes changed:** `radmix_performance.md`, `progress.md`, `handover.md`.

## 2026-12-06 (manica01): Pair-Montgomery batch inversion in `slice_coef()` (`pair_montgomery`)

- **Done:** replaced the two divisions per genotype (`1/x`, `1/y`) in
  `slice_coef()` (`src/radmix_kernels.cpp`) with in-register
  Pair-Montgomery simultaneous inversion (Montgomery 1987, `inv = 1 / (x * y)`,
  `rx = y * inv`, `ry = x * inv`, with a cold post-loop fallback when
  `min_xy <= 0` for impossible genotypes). Compared against 2-vector and
  4-vector tree Montgomery (spills / extra register pressure) and AVX2
  `vrcpps` + 2 Newton–Raphson FMA steps (port contention on FMA pipes);
  Pair-Montgomery beat all of them across every topology while using fewer
  instructions than `dev` and zero intrinsics.
- **Where:** branch `pair_montgomery` off `dev` (`92bbf29`), version
  `0.2.0.9004`.
- **Result:** balanced 3-repeat medians on `manica01`: `0.916–0.941x` on
  HGDP K = 3–10 (1P/8P), `0.990x` at K = 20, `0.925–0.938x` on AADR K = 5–8
  (bit-exact), `0.953–0.967x` on depth-2 GLs, `0.886–0.952x` on mixed P+E
  (`4P+4E`, `8P+8E`, `unpin16`, `8P+16E`), and `0.780–0.830x` on `8E`.
  Full 53-bit FP64 precision (`max|dQ| <= 1.5e-11`, bit-identical on
  pseudohaploids/homozygotes, bit-identical 1 vs 8 threads).
- **Notes changed:** `radmix_performance.md`, `progress.md`, `handover.md`.

## 2026-12-06 (manica01): BPP Cholesky + AVX2 upper-triangle QP solver (`qp_bpp_avx`)

- **Done:** investigated novel speedups for `gt_radmix()` on `manica01`.
  Anderson Acceleration (12+ variants) was 1.15–2.0x slower than ZAL
  (root cause: `(U - V)'(U - V)` suppresses slow modes by `(1 - lambda)^2`
  vs ZAL's oblique `U'(U - V)`); a spin-off midpoint retry prototype
  (`qn3_ret1.patch`) was saved under `dev_notes/radmix_qn_retry/` to
  benchmark on genotype likelihoods. Cached/diagonal-rescaled Hessians had
  a narrow ceiling (Hessian accumulation is already ~20–25% of runtime) and
  shifted modes on random starts. Fresh `perf` profiling showed baseline
  SSE2 `sweep()` + `qp_solve_column()` taking 9.4% at HGDP K = 10 and
  22.4% at K = 20. Replaced the P-side box QP solver with exact `[0, 1]^K`
  Block Principal Pivoting (BPP) Cholesky (cached `1/L_kk`, Murty
  anti-cycling) and replaced the sweep fallback with an AVX2 + FMA
  padded upper-triangle `sweep_upper()` and division-free step-length loop.
- **Where:** branch `qp_bpp_avx` off `dev` (`bbbda90`), version `0.2.0.9003`.
- **Result:** QP share on HGDP K = 20 drops from 22.4% to 6.5% (99.95% BPP
  hit rate, 1.28 avg passes after iter 4). Balanced 3-repeat P-core
  benchmarks: 0.855–0.926x on EUR K = 12–16 and HGDP K = 10–20, 0.946x on
  GL K = 8, 0.738x on AADR K = 8, neutral (0.98–1.00x) at K <= 5, and
  bit-identical 1 vs 8 threads. Verified across pure E-cores (`8E`), mixed
  `4P+4E`, `8P+8E`, unpinned 16 threads, and all 24 cores (`8P+16E`): wins
  cleanly on every topology (`0.848–0.915x` on EUR K = 16 / HGDP K = 20)
  with no per-core-type tricks needed.
- **Notes changed:** `radmix_performance.md`, `radmix_qn_retry/`,
  `README.md`, `handover.md`, `progress.md`.

## 2026-12-03 (laptopX1, manica01): clean-up before CRAN (`cleanup`)

- **Done:** a clean-up of the whole package (comments, dead code,
  simplifications with identical results, shorter and accurate roxygen),
  asked by Andrea on 2 Dec: five branches from `dev` c564864, one per area,
  each by one agent and checked commit by commit by another (67 commits),
  merged into `cleanup`; then five fixes of behaviour found on the way,
  each with a test that fails before it.
- **Where:** branch `cleanup` (merges 7f2fdd5..a724708, then a8ec91a..006fb2c,
  version 0.2.0.9002), PR #58.
- **Result:** the clean-up changes no results (full suite, 25 seeded
  scenarios, 23 of fastmixture); `R CMD check --as-cran` gives the 2 NOTEs
  of `dev`.
- **Decisions:** one PR; fix the cgroup warning, the streaming options,
  three clumppling checks and the tool flags; keep the kernels' benchmark
  switches with a `static_assert`; delete three `data-raw/` leftovers
  (Andrea, 3 Dec).
- **Notes changed:** `cleanup_2026-12.md` (new), `radmix_performance.md`,
  `admixture_implementation.md`, `clumppling_implementation.md` (stale
  statements), `README.md`, `handover.md`, `summary.md`.

## 2026-12-02 (laptopX1): PR #57, `svd_scores` without `svd_weights`

- Andrea chose `svd_scores` only; `svd_weights` removed from
  `svd_shrinkage` (a9bcf92: `radmix_als_cpp()` back to `dev`'s code,
  `count` and `weights` arguments gone), kept under the tag
  `archive/svd-weights` (43a7b28). PR #57 into `dev`; SVD and
  `gt_radmix` tests pass, no lints. `admixture_implementation.md` records
  the decision.

## 2026-12-02 (laptopX1, manica01): `init = "svd_block"` (#56), `svd_scores` and `svd_weights`

- **Done:** #56 merged into `dev` (`init = "svd_block"`: randomised SVD
  start for genotypes, missing genotypes imputed on the fly, sharing the
  plumbing of the likelihoods); a 20% slowdown of X b on likelihoods found
  by timing against `dev` and fixed (964f517). Then, on `svd_shrinkage`,
  `svd_scores` (`"least_squares"`, `"plink"`) and `svd_weights` correct
  the start for the shrinkage of individuals with many missing genotypes.
- **Where:** 6604f48 (merge of #56); `svd_shrinkage` 42213da, 70ebd20
  (0.2.0.9001), not yet a PR.
- **Result:** likelihoods: the SVD 3% faster than `dev`, identical
  results. AADR (5,242 x 379,851): least squares scores raise the start's
  log-likelihood by 1.5 million units, but every SVD start reaches the
  same mode; at K = 9 it is 155,000 units below random starts.
- **Decisions:** `init = "random"` stays the default, `"svd"` and
  `"svd_block"` offered (Andrea); the corrections are options, off by
  default (Andrea).
- **Then:** 30 ALS solutions and element-wise weighted ALS (likelihood
  weights) tried on the AADR: same basin, same mode; the weighted ALS
  dropped (tag `archive/svd-als-elementwise`).
- **Notes changed:** `admixture_implementation.md`, `admixture_svd_block/`,
  `README.md`, `handover.md`.

## 2026-11-28 (laptopX1): #54 merged, on `main` (#55)

- **Done:** the reference index lists `tidypopgen::gt_admixture` under
  ADMIXTURE (pkgdown links to tidypopgen's page) and orders the tools
  managing, ADMIXTURE, ADAMIXTURE, fastmixture (Andrea); #54 merged into
  `dev`, then `dev` into `main` (#55).
- **Where:** 452423b, merges 6ff655e (`dev`) and 4b0b83e (`main`).
- **Result:** CI green on both PRs; `main` = `dev` outside `dev_notes/`,
  0.2.0, ready to submit.
- **Decisions:** ship the re-export in 0.2.0 (Andrea).
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-11-28 (laptopX1): re-export of `gt_admixture()` (PR #54)

- **Done:** planned the move of `gt_admixture()` from tidypopgen into
  tidygenclust (re-export, then move, then deprecate in tidypopgen), and
  added the re-export.
- **Where:** branch `reexport_gt_admixture`, 70d8b3f, PR #54 (open).
- **Result:** `tidygenclust::gt_admixture` is identical to tidypopgen's; no
  masking message when both are attached.
- **Decisions:** re-export first, no version bump (Andrea).
- **Notes changed:** `admixture_move.md` (new), `handover.md`, `summary.md`,
  `README.md`.

## 2026-11-28 (laptopX1): cran-comments.md; ready to submit

- `cran-comments.md` with the test environments and the notes of the
  remote checks (Andrea approved the draft): #52 into `dev`, #53 into
  `main` (merged without waiting for the last CI jobs: build-ignored file
  only). `main` = `dev`, 0.2.0, for Andrea to submit.

## 2026-11-28 (laptopX1): remote checks for CRAN; UBSan fix (#50)

- R-hub workflow added (#48, #49); win-builder (R-devel): only the
  new-submission note and possibly misspelled words (natively,
  pseudohaploid, tidypopgen: now quoted). R-hub linux, macos-arm64,
  windows OK; m1-san found undefined behaviour in `q_side_stream()`
  (`&acc_g[...]` of an empty vector with one chunk), fixed in #50 (results
  unchanged; local GCC UBSan: tests with NOT_CRAN=true and examples clean).
- Joan Saurina as author (Andrea). #51 brought #50 to `main`; R-hub
  re-run on it (linux, m1-san, macos-arm64, windows): all OK, no
  sanitizer reports.
- Skill `submit-to-cran` updated: add the R-hub workflow in the pre-checks.

## 2026-11-28 (laptopX1): examples for CRAN (PR #45)

- Merged #45 and #47 (CodeRabbit's corrections to two examples' comments;
  `gt_radmix_data()` left without example: exported for tidypopgl only,
  internal) into `dev`, and `dev` into `main` (#46); version 0.2.0.
- `cran_examples`, PR #45 into `dev`: examples for every exported function
  that had none (Cape Verde runs for clumppling; tidypopgen's Anolis for
  fastmixture and ADAMIXTURE, in `\donttest`, only if installed; installers
  in `\dontrun`). `--as-cran` examples OK, also with `--run-donttest`; CI
  green. Version kept at 0.2.0 (not yet submitted).

## 2026-11-28 (laptopX1): 0.2.0 on main, ready for CRAN

- #43 (merge commit into `dev`): `main`'s #40 merged with `-s ours`, its
  article edits applied on top (squash of `articles_revised`, own changes
  after #32 only); `dev`'s description of `gt_radmix()` (#33, #41) kept
  where they conflicted. Conda snapshots of 1 Nov taken from `main`.
- tidypopgen (>= 1.1.0), from CRAN, no `Remotes`; version 0.2.0;
  `cran-comments.md` (build-ignored).
- `R CMD check --as-cran` (tidypopgen 1.1.0 from CRAN): 0 errors, 0
  warnings, 3 notes (new submission; local flag; V8 missing). Tests with
  `NOT_CRAN=true`: 4053 passed. CI green on all platforms.
- #44 (`dev` into `main`, merge commit): `main` = `dev` (same tree).
- The annex USB drive kept disconnecting (lost writes); work done in a
  clone on the internal drive, removed afterwards.

## 2026-11-28 (laptopX1): old branches deleted; tidypopgl's prefetch merged

- Checked that `ccr-fd217561-izn297` is in `dev` (its tip inside #41's
  head, whose tree is 6e33825) and deleted it on origin (Andrea).
  tidypopgl's branch of that name, with the prefetch function, was not
  merged: ported (pieces of 128 KB, as here) and merged as tidypopgl#91,
  which requires tidygenclust >= 0.1.5.9010.
- Deleted (Andrea's go-ahead): `adamixture-1.9.6-benchmark` (origin and
  local; PR #39 closed, integrated in the article), the local
  `ada196_article` and `radmix_review_fixes` (inside #41). Kept:
  `hgdp_plots` (until some runs are redone, Andrea) and `windows` (WSL
  support, not in `dev`).
- Found: `main` has #40 and two conda snapshot commits not in `dev`.

## 2026-11-26/27 (laptopX1, manica01): chunks for the Q side in memory; the article's fits in memory again

- Andrea, 26 Nov: keep the streaming defaults (stream above 0.8 x the
  memory available, prefetch in pieces of 128 KB, alternation on), and
  take the Q side in chunks for data in memory too.
- c521e36: `chunk_q`, for a Q side of one segment (8,192 individuals or
  more) when the data are not streamed; identical results (tests with
  chunks of one byte, K = 2 and 8, with and without fixed individuals).
- manica01, quiet, 8 P-cores: chunks of 8-64 MB are 15-19% faster than
  the usual layout on 10,000 x 150,000, 50,000 x 100,000 and
  250,000 x 200,000, and within about 2% of each other; 64 MB kept
  (79e21c4, best on the largest data). NEWS item.
- The article's fits in memory rerun with 79e21c4 (manica01, quiet,
  06:24-07:02; 4503fdd): 5 GB 214 s (was 255), 50 GB 1,711 s (was 2,173),
  same log-likelihoods; the streamed runs, always chunked, now take
  1.29-1.55 times the time in memory on the NVMe (50 GB under 8 GiB:
  1.34, was 1.05). The first comparison understated the cost of the disk.
- Changed: `radmix_streaming.md` ("Chunks in memory", "The article's
  runs").

## 2026-11-25/26 (laptopX1, manica01): the article's section on data larger than the memory

- 524b347: the log-likelihood pass inlines `loglik_slice()` again (the
  merge had made it two calls per slice): 7-11% faster than before the
  merge on one thread; whole fits unchanged. The 3-4% slowdown of eur on
  one thread in the gate did not reproduce (5 rounds: equal).
- Version 0.1.5.9007 (870cff4). HGDP check on manica01: 5.07 s on 8
  threads and 40.2 s on 1, as in the article (Andrea: no rerun).
- Article (Andrea, 25 Nov: 250,000 individuals; a bed file; in memory,
  SSD and throttled): 5 GB (50,000 x 100,000) under 4 and 1 GiB caps on
  the NVMe, 500 and 150 MB/s; 50 GB (250,000 x 200,000) under 8 GiB on
  the NVMe and 500 MB/s. 1 GiB of 5 GB: 30% longer than in memory on the
  NVMe; 8 GiB of 50 GB: 5% longer, 3.4 times at 500 MB/s; identical
  results; R at most 0.40 GB. Section written and rendered (03c7161).
- Changed: `radmix_streaming.md` ("The article's runs").

## 2026-11-24/25 (laptopX1, manica01): streaming merged and measured on the desktop

- `ccr-fd217561-izn297` merged into the local `ada196_article` (349c929;
  the blocked Hessians combined with the streaming accumulators, tests at
  K = 2, 3, 7, 8 bit-identical: 24908ae). Nothing pushed (Andrea).
- manica01, 8 P-cores: in memory, identical results, equal times except
  eur on one thread, 3-4% slower (open). Out of core, identical estimates
  in 72 runs; streaming 1.1-1.6 times its time in memory on the NVMe,
  `dev` up to 16 times (it reads a 1.5 GB file 100 times).
- Fixed: the prefetch read 1/16 of each chunk (madvise pieces of 2 MB,
  128 KB honoured per call: b07f087), and `run_capped.sh` gave systemd a
  relative path for the throttle, which it ignores (df19269).
- The article's section on data 5 times the memory is postponed until
  Andrea decides on the streaming changes (`handover.md`, task 0).
- Changed: `radmix_streaming.md` ("Desktop", "Left to do"),
  `data-raw/radmix/stream/` (desktop scripts and results).

## 2026-11-20 (laptopX1): bounds of likelihoods decided; clean-up

- Andrea decided to keep `[1e-5, 1 - 1e-5]` for estimates from genotype
  likelihoods, as for genotypes, not NGSadmix's 1e-9 (recorded in
  `admixture_implementation.md`, "Genotype likelihoods").
- Deleted on laptopX1: the local `radmix_extensions` (ae6bb5c, the head of
  #38) and the untracked `data-raw/radmix/perf_verification/`; its
  `svd_vs_random_q_hgdp.rds` (97 KB, not in the archive tag) moved to
  `/media/andrea/annex/tmp/claude/tidygenclust/kept/`.
- Deleted on manica01: `~/tgc_newspeed_work`, `~/tgc_bench_article`,
  `~/tgc_supfused_work`, `vignettes/articles/data/hgdp/runs` (about 6.4 GB).

## 2026-11-20 (manica01): the website shows main at the root, dev at /dev/

- Since 9989231 (31 Oct) the pkgdown workflow also built pushes to `dev`
  into the root of `gh-pages`, so the landing page showed `dev`.
- ac79eb4 (`dev`): the workflow sets `PKGDOWN_DEV_MODE` from the branch
  (`dev` -> `/dev/`; main and releases -> root); `_pkgdown.yml` uses
  `development: mode: auto` for local builds. f600f3f: README links to
  the `/dev/` site.
- `gh-pages` root restored to main's last build (efec401, tree of 56c5d2a
  from main 0fc9c8b, 17 Oct) (Andrea). Main gets the new settings when
  `dev` is merged; until then its builds still go to the root, as wanted.
- Checked live: root 0.1.5 (no dev-only articles), `/dev/` 0.1.5.9006
  with `noindex` (deploy 4981fef touched only `dev/`).

## 2026-11-19 (manica01): tidypopgl's PR #47 merged

- Andrea squash-merged tidypopgl's #47 into `gl_workflow` (201f29f):
  `gl_workflow` now requires tidygenclust 0.1.5.9006. Its squash message
  held the notes' skip marker, so GitHub ran no CI on it; tidypopgl's
  60d956d runs the CI of its #46 on the merged code.

## 2026-11-19 (manica01): tidypopgl's `gl_workflow` with `dev`; version 0.1.5.9006

- tidypopgl's `gl_workflow` works with `dev` (b14fdeb) on all three CI
  platforms except one test, which still expected `gt_radmix(crossval =
  TRUE)` to stop on likelihoods (#38 made it work).
- `dev` bumped to 0.1.5.9006 (d889f63), so that tidypopgl can require the
  version with cross-validation and SVD starts for likelihoods (Andrea).
- tidypopgl PR #47 (`radmix_source_speed` into `gl_workflow`): requires
  0.1.5.9006, tests cross-validation through its source, and its vignette
  chooses `k` by cross-validation; full suite passed on manica01, CI on
  the PR running.
- `radmix_extensions` deleted on origin and manica01 (Andrea).

## 2026-11-18 (laptopX1): PR #38 merged

- CI of PR #38 green on all platforms; squash-merged into `dev` (df747aa)
  at Andrea's request.
- 17 local branches without origin and the `coverage-speed` worktree
  deleted on laptopX1 (Andrea's request); tips saved in
  `/media/andrea/annex/tmp/claude/tidygenclust/deleted_branches_2026-11-18.txt`.

## 2026-11-18 (laptopX1): `svd_power`, PR #38

- At Andrea's request, new `gt_radmix()` argument `svd_power` (default 3)
  for the power iterations of the randomised SVD of likelihoods (014eb30,
  branch `radmix_extensions`); stale `@param init` sentence fixed.
- `test_radmix_svd.R`, `test_gt_radmix.R`, `test_radmix_cv.R` pass (-O2).
- PR #38 (`radmix_extensions` into `dev`) opened for Andrea's review.

## 2026-11-18 (manica01, overnight): extensions of `gt_radmix()` (branch `radmix_extensions`)

- Unattended evening/night session (claude_jobs#3, P3 "Extensions"),
  branch `radmix_extensions` from `dev` 00deb4f, pushed, not merged:
  fused pass for supervised fits (ec7ff9a; fits 0.88-0.89 of the time,
  HGDP K = 5, 139 or 660 references, 1 and 8 threads, Q and P
  bit-identical); cross-validation (ecc0841) and SVD starts (4ed9ceb) for
  genotype likelihoods; obsolete test expectations removed (9b05912);
  `slice_gl()` and `loglik_gl_slice()` inlined into the AVX2 clones (9659e51).
- tidypopgl branch `radmix_source_speed` (pushed): a faster source; with
  both, likelihood fits take 0.80 (1 thread) and 0.83 (8) of the time.
- CV of likelihoods chose the simulated K in 12/12 cases; SVD starts of
  likelihoods converged faster and higher at K = 5.
- Checks: full suite NOT_CRAN (22 files, 3871 expectations), `R CMD check
  --as-cran` (0 errors, 0 warnings, 3 environment notes); tidypopgl's suite
  passes with the branch (44 files, 7119).
- Notes: `admixture_implementation.md`, `radmix_performance.md`,
  `radmix_extensions_2026-11/`.

## 2026-11-18 (manica01): attribution merged into `dev`

- Andrea approved the new `cph` roles (Ko and Lange restored; Ioannidis
  Lab, Meisner, Lopatin, Kassambara) and asked to merge: `code_attribution`
  (4c8464d attribution, d41248d `radmix_cv.R` comment, then these notes)
  fast-forwarded into `dev` and pushed; the branch is deleted.

## 2026-11-18 (manica01): provenance of the clumppling code; text for the paper

- Same audit for `gt_clumppling()` (branch renamed `code_attribution`,
  still uncommitted): the Hungarian solver is adapted from cp-algorithms
  (Andrey Lopatin, CC BY-SA 4.0, compatible with GPLv3) and `.get_legend()`
  is copied from ggpubr (GPL >= 2); neither was credited. Both added to
  `COPYRIGHTS` and DESCRIPTION (`cph`); file headers now name the source
  functions and licences of the clumppling, python-louvain and
  markov_clustering ports (comments only; builds). Fixed "anative" in
  `?gt_clumppling`.
- `radmix_methods_text.md` became `paper_methods_text.md`, with a short
  paragraph on `gt_clumppling()` (Andrea asked for one short paragraph).

## 2026-11-18 (manica01): provenance of the radmix code; text for the paper

- Branch `radmix_attribution` (from `dev` 54ce6cd, not committed yet):
  audited the code of `gt_radmix()` against OpenADMIXTURE.jl (401ac5c),
  ADAMIXTURE 1.8.9 and fastmixture 1.3.0. Translated from OpenADMIXTURE.jl
  (MIT): the QP solver, the projections, the quasi-Newton step, the
  structure of the fitting loop; adapted from ADAMIXTURE (BSD-3): the ALS
  of the SVD start; derived from fastmixture (GPL-3.0-only):
  `py_rfastmixture.py`. The kernels are original.
- Gaps fixed: ADAMIXTURE and fastmixture were missing from `COPYRIGHTS`
  and DESCRIPTION; Ko and Lange (dropped as `cph` in #33) restored; each
  derived file now names its source, licence and changes (comments only;
  builds). Also a stale comment in `radmix_cv.R`.
- New `paper_methods_text.md`: two paragraphs for the paper.

## 2026-11-17 (manica01): PR #36 merged; branches deleted

- Andrea merged PR #36 into `dev` (47f5780).
- Deleted on origin: `newspeed`, `supervised` (records in the tags
  `archive/newspeed`, `archive/supervised`), `newspeed_supervised`,
  `coverage-speed`; locally on manica01 also `newspeed_port`, `adamixture`,
  `rewrite`, `openadmixture`, `rclump`, and the worktrees of the old
  branches. Kept: `articles_revised`, `hgdp_plots`, `windows` (not merged).
- `tgc-desktop-checks.timer` disabled.

## 2026-11-16 (manica01): full HGDP benchmark in the article

- `admixture_benchmark.Rmd` now reads `data/admixture_benchmark` (full
  HGDP, 1043 x 130,943, K = 5; desktop P-cores, `newspeed_port` 2e2f5b4 at
  -O2), and its provisional note is gone (5eb3c73). The runs took 2.4 h.
- `gt_radmix()` from the command line: 39.8 s on 1 core, 6.6 s on 8
  (ADMIXTURE 326 / 360 s, fastmixture 455 / 69 s, ADAMIXTURE 75 / 10.7 s,
  OpenADMIXTURE.jl 220 / 50 s). ADMIXTURE ends 9.6 below the others in
  log-likelihood; the article's sentence on local optima now says so.
- ADMIXTURE's `-j` does not speed it up here (as in the quick run).

## 2026-11-16 (manica01): the port is faster than `dev`

- Whole fits, `dev` (a20eb08) against `newspeed_port` (2e2f5b4), desktop,
  idle, 3 alternated rounds: 0.78-0.85 of `dev`'s time on EUR K = 3-4 and
  HGDP K = 5-10 at 1 and 8 threads, except HGDP K = 10 on 1 thread (0.92:
  `dev` gained there with #35). Same iterations, log-likelihoods within
  7.4e-16, thread-invariant. Table in `radmix_performance.md`; data in
  `radmix_port_timing_2026-11/`.
- The full HGDP benchmark of `admixture_benchmark.Rmd` runs next, unattended
  (systemd `tgc-port-bench`, `~/tgc_bench_article/status.md`).

## 2026-11-16 (laptopX1): PR #37 closed; plan before the merge of #36

- PR #37 closed as superseded by #36 (its test change is in #36 unchanged;
  covr keeps `-O0`, with `test_radmix_vs_admixture.R` skipped under covr).
- **Decided (Andrea):** before merging #36, time `newspeed_port` against
  `dev` on the desktop to confirm the speed gain, then run the full HGDP
  benchmark of `admixture_benchmark.Rmd` (which shows only the `quick` run
  so far) and update the article on `newspeed_port`. The old P3 timing
  item (port against `newspeed`) is replaced by the first.

## 2026-11-16 (manica01): newspeed_port verified on the desktop

- `R CMD check --as-cran` of 3f2a8e4: 0 ERROR, 0 WARNING, 5 known NOTEs;
  tests FAIL 0, PASS 3517, CPU/elapsed 1.07.
- `NOT_CRAN=true R CMD check`: 1 NOTE (`.git`, an artefact of building
  from a worktree); FAIL 0, SKIP 1, PASS 3832, with the ADMIXTURE
  comparison and fastmixture.
- Not covered: `test_gt_adamixture.R` (python `adamixture` not installed on
  manica01). Results: comment on PR #36. PR #36 now waits only for
  Andrea's review.

## 2026-11-16 (laptopX1): why covr was slow; PR #37 folded into #36

- **Timing** (overnight, one run per set-up, laptop): under covr,
  `test_radmix_vs_admixture.R` (4-thread fits of EUR_subset) took 45 of the
  50 min of the suite, against 1 min at -O2. A plain `-O0 --coverage` build
  is as slow, plain `-O0` takes 9 min: gcov's counters in the threads, not
  covr nor -O0. `-O1` gains nothing. `OMP_NUM_THREADS` does not limit the
  tests (they pass `n_cores`). Details: `covr_timing_2026-11.md`.
- **Decided (Andrea):** skip that file under covr (850185b): the suite takes
  5 min under covr, coverage unchanged (96.83%); keep covr's default flags
  (PR #37's `-O1` dropped); tests run on CRAN use at most 2 threads (the
  fold tests of `test_radmix_cv.R`, 99eef49); PR #37's test changes
  cherry-picked onto `newspeed_port` (7a3c206, 850185b), so that one branch
  is verified on the desktop; #37 to be closed.
- **CI** on 0a6848e: every check passes; the coverage job takes 6.5 min
  (was 25-45), coverage 96.83%.

## 2026-11-15 (laptopX1): test-coverage fixed; out-of-bounds index in #36

- **Codecov:** `test-coverage` on `dev` failed only at the upload: Codecov
  answered "This repository is deactivated" from 12 Nov (last upload 5 Nov),
  although its API said active. Not the secret (unchanged since June 2025,
  accepted) nor the org (tidypopgen uploaded on 14 Nov). Andrea deactivated
  and reactivated the repository on Codecov; uploads work again (PR #37,
  20:48). PR runs had hidden it: `fail_ci_if_error` is off on PRs.
- **Bug in #36:** the coverage job aborted in `test_radmix_cv.R`: libstdc++
  bounds checks (on by default at -O0 with GCC 15, as under covr) caught
  `&q_sup[K * (i + 1)]` in `set_fixed()` (`radmix_fit.cpp`), one past the
  end for a last individual that is a reference. Fixed in 3192e45
  (`std::copy_n`); full suite clean with `-D_GLIBCXX_ASSERTIONS` under gdb.
- **PR #37** (`coverage-speed`, open): covr at `-O1` plus
  `-D_GLIBCXX_ASSERTIONS`; and `test_gt_adamixture.R` compares the thread
  variables before and after the fit (python's copy of the environment
  restored an `OMP_NUM_THREADS` that R had unset). `OMP_NUM_THREADS: 1` was
  tried and removed (Andrea chose A+B).
- **Result:** CI test times under covr are too noisy to judge `-O1`: the same
  `-O0` setup took 45.6 and 33.8 min, `-O1` 25.4 and 44.3 min; R CMD check
  runs the same tests in 4.2 min. Coverage 96.77% at `-O1`, 96.76% at `-O0`.

## 2026-11-15 (laptopX1): newspeed and supervised ported onto dev

- **Done:** rebuilt the package commits of `newspeed` (fused pass, CV bit
  mask, AVX2 inlining, cheaper log-likelihood, tile settings,
  `cv_max_iter`/`cv_rtol`) and `supervised` (supervised analyses, ADMIXTURE
  fixture, docs) on top of #35, with the resolutions of the merge
  `newspeed_supervised`; the kernels keep the GL template parameter, and
  `slice_gl()` reads the free individuals of a supervised fit through their
  index, so both features also work on genotype likelihoods. Then the two
  decided defaults, and the notes.
- **Where:** PR #36 (open), branch `newspeed_port`, commits 32aeab2 to
  the commit of this entry, on `dev` a20eb08; tags `archive/newspeed` (ec96315) and `archive/supervised`
  (fc43f9b) keep the old branches' records.
- **Result:** the full test suite passes on an -O2 build (3918
  expectations, none skipped, with the ADMIXTURE, OpenADMIXTURE.jl and
  NGSadmix fixtures); the new likelihood tests fail without the indexed
  read. Not timed yet (desktop item in `handover.md`).
- **Decisions:** (Andrea) newspeed defaults as recommended: `cv_rtol` 1e-7
  (implemented as `max(rtol, 1e-7)`), no subset start, FMA rounding
  accepted, inlined log-likelihood, `MIN_Q_TASKS` 128, automatic bit mask;
  the supervised API as built. (Claude) supervised analyses allowed for
  genotype likelihoods, for Andrea's review in the PR.
- **Notes changed:** `radmix_performance.md`, `admixture_implementation.md`;
  new `README.md`, `summary.md`, `handover.md`, `progress.md`.
