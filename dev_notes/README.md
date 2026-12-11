# Developer notes of tidygenclust

Notes for developers and Claude sessions. Start with `summary.md` and
`handover.md`.

## Living documents

- `summary.md`: status and priorities, one section per job in
  dramanica/claude_jobs (for Andrea).
- `handover.md`: branches, next tasks, desktop queue and backlog (for the
  next session).
- `progress.md`: the log of major activity, newest first.

## `gt_radmix()` (native ADMIXTURE)

- `admixture_implementation.md`: the design, from first principles: the
  model, the algorithm, the kernels, cross-validation, supervised analyses
  and genotype likelihoods; the timing of `init = "svd_block"` against
  `dev` on likelihoods, and the comparison of `svd_scores` and the
  dropped `svd_weights` on the AADR (2 Dec 2026), are in
  `admixture_svd_block/`.
- `radmix_performance.md`: what made it faster, what was tried and
  rejected, the leads left, and where the full records are archived
  (tags `archive/radmix-perf-verify`, `archive/newspeed`,
  `archive/supervised`); the timing of the port against `dev` (16 Nov
  2026) is in `radmix_port_timing_2026-11/`.
- `radmix_streaming.md`: data larger than the memory: the passes walk the
  loci in chunks, prefetch the next one and alternate their direction; the
  design, the benchmark under memory caps and disk throttles, and what is
  left (scripts in `../data-raw/radmix/stream/`).
- `radmix_extensions_2026-11/`: the scripts and results of the extensions
  of 18 Nov 2026 (branch `radmix_extensions`): supervised fused pass
  timings, cross-validation of likelihoods choosing K, SVD starts of
  likelihoods, and the timings of tidypopgl's sources with the inlined
  likelihood helpers.
- `radmix_stack_bench_2026-12.md`: the benchmark of the four stacked
  admixer branches (0.3.0.9004) against 0.3.0 on manica01 (8 Dec 2026):
  0.71-0.91 of the time at K = 8-20, 1-2% slower at K <= 5, neutral on
  simulated likelihoods; scripts and results in
  `radmix_stack_bench_2026-12/`.
- `radmix_gl_simulations.md`: hard genotype-likelihood simulation suite
  (`400 × 50,000`, `0.5×–4×` + mixed depth, overspecified `K = 5` on true
  `K = 3` via `tidypopgl::gl_tibble`), reproducible script, and per-depth
  results for damped QN retries and `GL_CURV_FLOOR = 0.0`.
- `radmix_qn_retry/`: prototype patch `qn3_ret1.patch` (superseded by
  `radmix_qn_damp`, `0.3.0.9001`) and the December 2026 Anderson Acceleration
  / ZAL screening results.
- `../data-raw/radmix/README.md`: the test fixtures (ADMIXTURE,
  OpenADMIXTURE.jl, NGSadmix) and how to regenerate them.
- `../data-raw/radmix/gl/REPORT.md`: the validation and benchmarks of
  genotype likelihoods.
- `../data-raw/radmix/Notes_to_do`: the older backlog.

## `gt_clumppling()`

- `clumppling_implementation.md`: the native port of clumppling, its
  validation, and the origins of its code (licences).

## Package-wide

- `admixture_move.md`: the plan to move `gt_admixture()` from tidypopgen
  into tidygenclust (re-export in #54, then the move, then the deprecation
  in tidypopgen), and what must change in each package.
- `paper_methods_text.md`: text for the paper on how `gt_radmix()` and
  `gt_clumppling()` work and compare with the programs they replace, with
  the sources of each statement and a sentence crediting the ported code.
- `simplification_plan.md`: the simplification plan (completed in #34).
- `cleanup_2026-12.md`: the clean-up before CRAN (December 2026): five
  branches by area merged into `cleanup`, how they were verified, the
  fixes Andrea chose, and the findings left open.
- `cran_checks_2026-12-06.md`: pre-submission CRAN checks for `0.3.0`
  (local `R CMD check --as-cran`, docs, spelling, URLs, Rd sections,
  linting).
- `covr_timing_2026-11.md`: why covr was slow (gcov counters in
  multithreaded tests) and what was decided; data in `covr_timing/`.
