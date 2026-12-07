# tidygenclust: summary

Updated 2026-12-07 (laptopX1gen14). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygenclust: dramanica/claude_jobs#3

tidygenclust: `gt_radmix()`, the native implementation of ADMIXTURE's method (port, speed-ups, consolidation), and its extension to genotype likelihoods. Earlier log of the likelihoods: dramanica/claude_jobs#12.

**Status (2026-12-07).** `0.3.0` is prepared and merged to `main` (all local and remote CRAN checks clean; ready for Andrea to submit with `devtools::submit_cran()`). Four post-`0.3.0` branches integrating `admixer`'s speed-ups and diagnostics (`radmix_qn_damp` → `radmix_hess_f32` → `radmix_nconv` → `radmix_evaladmix`, `0.3.0.9001`–`0.3.0.9004`) are implemented, benchmarked on `manica01`, cleanly stacked off `dev`, and verified (4,190 PASS / 0 FAIL / 0 WARN, `R CMD check` clean, end-to-end `tidypopgl::gl_tbl` verified), ready to push and open PRs to `dev`. Handover: `dev_notes/handover.md`.

`main` has 0.3.0: `gt_radmix()` (native ADMIXTURE with streaming, cross-validation, supervised fits, genotype likelihoods, `init = "svd_block"`, `svd_scores`, and the December 2026 C++ speed-ups), native `gt_clumppling()`, and wrappers of ADAMIXTURE and fastmixture (ADMIXTURE re-exported from tidypopgen). Designs and numbers: `admixture_implementation.md`, `radmix_performance.md`, `radmix_streaming.md`, `clumppling_implementation.md`.

**Next steps**
- [ ] **P1** [andrea] submit `0.3.0` to CRAN from `main` (`devtools::submit_cran()`), confirm the CRAN email, then after acceptance tag the release (`usethis::use_github_release()`) and delete `cran_submission` / `cran_submission_0.3.0`.
- [ ] **P1** [andrea] push and merge the 4 stacked `admixer` PRs (`radmix_qn_damp`, `radmix_hess_f32`, `radmix_nconv`, `radmix_evaladmix`, `0.3.0.9001`–`0.3.0.9004`) into `dev`.
- [ ] **P2** [desktop] run ASan/UBSan (and valgrind on small fits) on medium data with forced streaming, K up to 12 and 8 threads (details in the handover's desktop queue): after the submission.
- [ ] **P3** [claude] move `gt_admixture()` into tidygenclust (`admixture_move.md`): tidypopgen first exports its autosome filter; a tidygenclust release with its own copy comes before tidypopgen deprecates its copy.
- [ ] **P3** [decide] the open findings of the clean-up (`cleanup_2026-12.md`, section 6): fastmixture's `chunk` default, EM priming order in projections, unread clumppling pair summaries, the growth of `inst/env_snapshots/`, `Inf` and tiny `radmix_chunk_mb`.
- [ ] **P3** [cleanup] delete the article's data and the builds on manica01 (`~/project_temp/claude/tidygenclust/stream/`, about 75 GB) and merged branches/worktrees (`cleanup_*`, `svd_shrinkage`, `benchmark-fastmixture2`, `cran-fixes-2026-12-06`) when no longer needed.

Backlog (P3, in `handover.md`): `-fprofile-update=single` under covr, the vignette's P comparison as code, P as a matrix or a data.frame (decide), bootstrap standard errors, the remaining speed leads, an EM-based PCA for the SVD start of likelihoods.

**Done**
- `admixer` integration (`radmix_qn_damp`, `radmix_hess_f32`, `radmix_nconv`, `radmix_evaladmix`; `0.3.0.9001`–`0.3.0.9004`): 2× damped QN retries + `GL_CURV_FLOOR = 0.0` (0.49–0.56x on GLs K=5, 0.84–0.95x on harder called fits) + KKT optimality check; `6x16` float Hessians for called genotypes at `K >= 8` (0.76–0.94x/pass, 0.62–0.70x wall at K=10–20); `n_conv`/`conv_tol` + `gt_admix_conv()`; `gt_evaladmix()` with `print`/`summary`/`tidy`/`autoplot`, all stacked cleanly off `dev` and verified (4,190 PASS, `R CMD check` clean, `tidypopgl` GL E2E verified), 7 Dec 2026.
- `0.3.0` CRAN prep (`cran-fixes-2026-12-06` / `cran_submission_0.3.0`): local `--as-cran`, R-hub (`linux`, `m1-san`, `macos-arm64`, `windows`), mac-builder and win-builder R-devel all clean; `DESCRIPTION`, `NEWS.md` and `cran-comments.md` updated and merged to `dev` and `main`, 6 Dec 2026.
- PR #64 (`benchmark-fastmixture2`): reran HGDP benchmark on `manica01` (`tidygenclust 0.2.0.9006`) and added `fastmixture2 2.3.0` to `admixture_benchmark.Rmd`, merged into `dev`, 6 Dec 2026.
- `hess_opt` (0.2.0.9006): hoisted P-side `qq`, SIMD `hess_buffer()`, multiversioned 2-locus `loglik()`, and zero-padding `6x8` `hess_block()` (9–14% faster at K = 10–20 on P/mixed cores, 4–5% on E-cores; bit-identical `Q`/`P`), 6 Dec 2026.
- PR #62 (`qp_reg_block`, 0.2.0.9005): zero-spill 2-locus register-blocked `qp = Q * P` (6–10% faster at K = 10–20, 2–5% at K = 3–5; bit-identical), 6 Dec 2026.
- PR #61 (`pair_montgomery`, 0.2.0.9004): Pair-Montgomery batch inversion in `slice_coef()` (6–8% faster on P-cores, 6–11% on mixed P+E, 17–22% on E-cores, 3–5% on GLs), 6 Dec 2026.
- PR #60 (`qp_bpp_avx`, 0.2.0.9003): BPP Cholesky + AVX2 upper-triangle `sweep_upper()` box-QP solver (7–15% faster at K = 8–20), 6 Dec 2026.
- PR #58 (`cleanup`, 0.2.0.9002) merged into `dev`, 6 Dec 2026.
- PR #57 (`svd_scores`) merged into `dev` (c564864), 2 Dec 2026.
- #56 merged into `dev` (6604f48): `init = "random"` the default, SVD starts `"svd"` and `"svd_block"` (block SVD as for likelihoods, 3% faster than before for those), 2 Dec 2026.
