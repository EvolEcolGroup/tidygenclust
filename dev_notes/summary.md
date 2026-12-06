# tidygenclust: summary

Updated 2026-12-06 (manica01). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygenclust: dramanica/claude_jobs#3

tidygenclust: `gt_radmix()`, the native implementation of ADMIXTURE's method (port, speed-ups, consolidation), and its extension to genotype likelihoods. Earlier log of the likelihoods: dramanica/claude_jobs#12.

**Status (2026-12-06).** PR #58 (`cleanup`, 0.2.0.9002) and four compounding `gt_radmix()` speed PRs — #60 (`qp_bpp_avx`, 0.2.0.9003), #61 (`pair_montgomery`, 0.2.0.9004), #62 (`qp_reg_block`, 0.2.0.9005), and #63 (`hess_opt`, 0.2.0.9006) — are merged into `dev`, and `benchmark-fastmixture2` (updated HGDP benchmark numbers on `manica01` with `fastmixture2` 2.3.0) is open as a PR to `dev`. 0.2.0 is still on `main`, prepared for CRAN on 28 Nov; which version to submit is to decide. Handover: `dev_notes/handover.md`.

`main` has 0.2.0: `gt_radmix()` (the native implementation of ADMIXTURE's method, with streaming of data larger than the memory, cross-validation, supervised fits and genotype likelihoods, used by tidypopgl), the native `gt_clumppling()`, and the wrappers of ADAMIXTURE and fastmixture (ADMIXTURE through tidypopgen). `dev` adds the SVD starts `init = "svd_block"` (#56) and `svd_scores` (#57), and, once the PR merges, the clean-up. Designs and numbers: `admixture_implementation.md`, `radmix_performance.md`, `radmix_streaming.md`, `clumppling_implementation.md`.

**Next steps**
- [ ] **P2** [review] PR #58 (`cleanup`): the clean-up before CRAN (`cleanup_2026-12.md`); merge when CI is green, then delete the five `cleanup_*` branches, `svd_shrinkage` and the scratch on manica01.
- [ ] **P2** [decide] which version goes to CRAN: 0.2.0 from `main` as prepared, or `dev` (SVD starts, `svd_scores`, the clean-up) as 0.3.0 after new remote checks? Recommended: 0.3.0. Then `devtools::submit_cran()`, tag, delete `cran_submission`.
- [ ] **P2** [desktop] run ASan/UBSan (and valgrind on small fits) on medium data with forced streaming, K up to 12 and 8 threads (details in the handover's desktop queue): after the submission.
- [ ] **P3** [claude] move `gt_admixture()` into tidygenclust (`admixture_move.md`): tidypopgen first exports its autosome filter; a tidygenclust release with its own copy comes before tidypopgen deprecates its copy.
- [ ] **P3** [decide] the open findings of the clean-up (`cleanup_2026-12.md`, section 6): fastmixture's `chunk` default, EM priming order in projections, unread clumppling pair summaries, the growth of `inst/env_snapshots/`, `Inf` and tiny `radmix_chunk_mb`.
- [ ] **P3** [cleanup] delete the article's data and the builds on manica01 (`~/project_temp/claude/tidygenclust/stream/`, about 75 GB) when Andrea no longer needs them.

Backlog (P3, in `handover.md`): `-fprofile-update=single` under covr, the vignette's P comparison as code, P as a matrix or a data.frame (decide), bootstrap standard errors, the remaining speed leads, an EM-based PCA for the SVD start of likelihoods.

**Done**
- `benchmark-fastmixture2`: reran HGDP benchmark on `manica01` (`tidygenclust 0.2.0.9006`) and added `fastmixture2 2.3.0` to `admixture_benchmark.Rmd` (`gt_radmix()`, `fastmixture2`, `ADAMIXTURE` all ~4.6–7.1 s on 8 cores, ~3.2–5.2 s with SVD), 6 Dec 2026.
- `hess_opt` (0.2.0.9006): hoisted P-side `qq`, SIMD `hess_buffer()`, multiversioned 2-locus `loglik()`, and zero-padding `6x8` `hess_block()` (9–14% faster at K = 10–20 on P/mixed cores, 4–5% on E-cores; bit-identical `Q`/`P`), 6 Dec 2026.
- PR #62 (`qp_reg_block`, 0.2.0.9005): zero-spill 2-locus register-blocked `qp = Q * P` (6–10% faster at K = 10–20, 2–5% at K = 3–5; bit-identical), 6 Dec 2026.
- PR #61 (`pair_montgomery`, 0.2.0.9004): Pair-Montgomery batch inversion in `slice_coef()` (6–8% faster on P-cores, 6–11% on mixed P+E, 17–22% on E-cores, 3–5% on GLs), 6 Dec 2026.
- PR #60 (`qp_bpp_avx`, 0.2.0.9003): BPP Cholesky + AVX2 upper-triangle `sweep_upper()` box-QP solver (7–15% faster at K = 8–20), 6 Dec 2026.
- PR #58 (`cleanup`, 0.2.0.9002) merged into `dev`, 6 Dec 2026.
- PR #57 (`svd_scores`) merged into `dev` (c564864), 2 Dec 2026.
- #56 merged into `dev` (6604f48): `init = "random"` the default, SVD starts `"svd"` and `"svd_block"` (block SVD as for likelihoods, 3% faster than before for those), 2 Dec 2026.
