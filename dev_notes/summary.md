# tidygenclust: summary

Updated 2026-12-11 (laptopX1gen14). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygenclust: dramanica/claude_jobs#3

tidygenclust: `gt_radmix()`, the native implementation of ADMIXTURE's method (port, speed-ups, consolidation), and its extension to genotype likelihoods. Earlier log of the likelihoods: dramanica/claude_jobs#12.

**Status (2026-12-11).** `0.3.0` is on `main`, all CRAN checks clean, ready for Andrea to submit. The four stacked `admixer` branches (`radmix_qn_damp` → `radmix_hess_f32` → `radmix_nconv` → `radmix_evaladmix`, `0.3.0.9001`–`0.3.0.9004`) are verified and, benchmarked overnight on manica01 against `0.3.0`, take 0.71–0.91 of the time at K = 8–20 on called genotypes (1–2% more at K ≤ 5, no change on simulated likelihoods); they are local, ready to push as 4 PRs to `dev` (now `0.3.0.9000`, up to date with `main`, #68); a fifth local branch, `evaladmix_adjusted_ld` (`0.3.0.9005`), prunes the HGDP of the evalAdmix article on r^2 adjusted for structure (tidypopgen #284, reviewed: sound, 3 fixes asked). Handover: `dev_notes/handover.md`.

`main` has 0.3.0: `gt_radmix()` (native ADMIXTURE with streaming, cross-validation, supervised fits, genotype likelihoods, `init = "svd_block"`, `svd_scores`, and the December 2026 C++ speed-ups), native `gt_clumppling()`, and wrappers of ADAMIXTURE and fastmixture (ADMIXTURE re-exported from tidypopgen). Designs and numbers: `admixture_implementation.md`, `radmix_performance.md`, `radmix_streaming.md`, `clumppling_implementation.md`.

The `admixer` stack adds damped quasi-Newton retries, float Hessians for called genotypes at K ≥ 8, an end-of-fit optimality (KKT) check, multi-start convergence testing (`n_conv`, `gt_admix_conv()`) and `gt_evaladmix()`. In the benchmark of 8 Dec (309 fits; `radmix_stack_bench_2026-12.md`) the gain grows with K (0.913 at K = 8, 0.714 at K = 20 on 8 P-cores) and reaches 0.46–0.53 where `0.3.0`'s steps stall; the optima are as good, results are thread-invariant and memory is unchanged. The large gains on likelihoods measured on 7 Dec (0.49–0.56) came from fitting K = 5 to simulations with 3 populations, where `0.3.0` rejected 82% of its steps (`radmix_gl_simulations.md`); ours were fitted at their true K and rarely stall. A follow-up with more seeds, rerunning that hard suite on the final builds, is queued.

**Next steps**
- [ ] **P1** [andrea] submit `0.3.0` to CRAN from `main` (`devtools::submit_cran()`), confirm the CRAN email, then after acceptance tag the release (`usethis::use_github_release()`) and delete `cran_submission` / `cran_submission_0.3.0`.
- [ ] **P1** [review] the 4 stacked `admixer` branches (`radmix_qn_damp`, `radmix_hess_f32`, `radmix_nconv`, `radmix_evaladmix`, `0.3.0.9001`–`0.3.0.9004`): a session pushes them and opens the PRs to `dev` on Andrea's OK, Andrea merges them in order.
- [ ] **P2** [decide] tidypopgen #284 (ancestry-adjusted LD): post the review on the PR, and who fixes its 3 issues (`insufficient = "remove"` removing neighbours, no QR fallback for rank-deficient subsets, `__int128` CRAN warning) plus a test for its fix of pseudohaploid clumping; then merge #284, and push PR 5 (`evaladmix_adjusted_ld`) after PR 4.
- [ ] **P2** [desktop] run ASan/UBSan (and valgrind on small fits) on medium data with forced streaming, K up to 12 and 8 threads (details in the handover's desktop queue): after the submission.
- [ ] **P2** [desktop] follow-up of the stack benchmark: 20 seeds of A and B on the multimodal cases (HGDP K = 20, AADR sub K = 5, 8, EUR K = 12, 16) and the hard likelihood suite of 7 Dec (`radmix_gl_simulations.md`, K = 5 on true K = 3, 10 seeds), about 2 h on 8 P-cores in `bench_stack/` on manica01: done when hit rates and the gain on stalling likelihood fits are known.
- [ ] **P3** [decide] the end-of-fit KKT check costs 1–2% at K ≤ 5: keep it always on (recommended: one pass, and it shows stalled fits) or run it only with `verbose = TRUE`?
- [ ] **P3** [claude] move `gt_admixture()` into tidygenclust (`admixture_move.md`): tidypopgen first exports its autosome filter; a tidygenclust release with its own copy comes before tidypopgen deprecates its copy.
- [ ] **P3** [decide] the open findings of the clean-up (`cleanup_2026-12.md`, section 6): fastmixture's `chunk` default, EM priming order in projections, unread clumppling pair summaries, the growth of `inst/env_snapshots/`, `Inf` and tiny `radmix_chunk_mb`.
- [ ] **P3** [cleanup] on manica01, delete the article's data and builds (`~/project_temp/claude/tidygenclust/stream/`, about 75 GB) when no longer needed, and `bench_stack/` (4.8 GB) after the follow-up; delete merged branches/worktrees (`cleanup_*`, `svd_shrinkage`, `benchmark-fastmixture2`, `cran-fixes-2026-12-06`).

Backlog (P3, in `handover.md`): `-fprofile-update=single` under covr, the vignette's P comparison as code, P as a matrix or a data.frame (decide), bootstrap standard errors, the remaining speed leads, an EM-based PCA for the SVD start of likelihoods.

**Done**
- Review of tidypopgen #284 (sound on the HGDP: matches `lm.fit` + `cor`, removes long-range LD from structure); the evalAdmix article and the vignette use the adjusted pruning (`ade1d71`, `f7910d5`, `cf283a3` on `evaladmix_adjusted_ld`); `dev` up to date with `main`, `0.3.0.9000` (#68), 11 Dec 2026.
- evalAdmix good practice in the vignette and the HGDP article (CV as a diagnostic, `n_conv`, advice of Garcia-Erill & Albrechtsen 2020 and the popgenDK tutorials), corrected citation of van Waaij et al. (2023) (`0ab5b05`, `20b079d`, `636c14f`; `R CMD check --as-cran` clean but for the usual 3 NOTEs), 10 Dec 2026.
