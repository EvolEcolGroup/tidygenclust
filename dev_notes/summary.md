# tidygenclust: summary

Updated 2026-12-02 (laptopX1). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygenclust: dramanica/claude_jobs#3

tidygenclust: `gt_radmix()`, the native implementation of ADMIXTURE's method (port, speed-ups, consolidation), and its extension to genotype likelihoods. Earlier log of the likelihoods: dramanica/claude_jobs#12.

**Status (2026-12-02).** 0.2.0 is on `main`, ready for Andrea to submit to CRAN (all checks passing, #45-#55). `dev` (0.2.0.9000) now starts `gt_radmix()` at random by default, with SVD starts `init = "svd"` and `"svd_block"` (#56); branch `svd_shrinkage` corrects the SVD start for missing data but did not change the maximum reached on the AADR, so whether to open a PR is Andrea's call. Handover: `dev_notes/handover.md`.

PR #38 (`radmix_extensions`, squash-merged into `dev` as df747aa on 18 Nov, CI green) added a fused pass for supervised fits (fits 0.88-0.89 of the time, the same estimates), cross-validation and SVD starts for genotype likelihoods, and inlined likelihood helpers; with tidypopgl's faster source (its branch `radmix_source_speed`), fits of likelihoods take 0.80-0.83 of the time. `dev` is now 0.1.5.9006, which tidypopgl's `gl_workflow` requires since its PR #47.

Streaming (`radmix_streaming.md`, "Desktop"): with 10,000 individuals and a third of a 1.5 GB file cached, a short fit takes 9.1 s on the NVMe (6.6 s in memory; `dev` 105.5 s, reading the file 100 times), 25 s at 500 MB/s (`dev` 318 s). The prefetch only read 1/16 of each chunk on the desktop; fixed (madvise in pieces of 128 KB), it saves 20-27% with many individuals.

`dev` holds PR #36 (merged 17 Nov: the speed-ups of `newspeed`, supervised
analyses, the benchmark article with the full HGDP run) and genotype
likelihoods (#35, 14 Nov), used by tidypopgl's `gl_workflow`, which
dropped NGSadmix. PR #38 added:
- **Supervised fits** evaluate each point and start the next iteration in
  one pass, as unsupervised fits do: the free individuals' Q side gives
  their update and log-likelihood, and a log-likelihood-only pass the
  references'. HGDP K = 5 (139 or 660 references): 0.88-0.89 of the time on
  1 and 8 threads, Q and P bit-identical.
- **Cross-validation of likelihoods:** the deviance
  `log max_x f(x) - log f(qp)` of each held-out individual and locus
  (ADMIXTURE's deviance for hard calls); it chose the simulated K in 12 of
  12 cases (depths 1-4 and genotypes).
- **SVD start of likelihoods:** a randomised SVD of the posterior dosages
  under emMAF frequencies, computed by passes over the source; at K = 5 on
  simulated data it converged 2.6-4x faster than random starts for two
  seeds of three, to higher maxima.
- **Speed of likelihood fits:** `slice_gl()` and `loglik_gl_slice()` now
  run in the AVX2 clones (they were 17% of a fit in baseline code), and
  tidypopgl's source decodes with one table lookup and AVX2 gathers (it
  was 23% of a fit).

The designs are in `admixture_implementation.md`, the timings in
`radmix_performance.md` and `radmix_extensions_2026-11/`.

**Next steps**
- [ ] **P2** [decide] PR for branch `svd_shrinkage`? (a) `svd_scores` and `svd_weights`, (b) `svd_scores` only, (c) close it and keep the notes. Recommended: (b): +1.5M log-likelihood at the start and fewer iterations, but the same maximum on the AADR; `svd_weights` adds nothing (`admixture_implementation.md`).
- [ ] **P2** [andrea] submit 0.2.0 to CRAN (`devtools::submit_cran()` from `main`; `cran-comments.md` ready), then, once CRAN accepts it, tag it and delete the branch `cran_submission` (`dev` is already 0.2.0.9000).
- [ ] **P2** [desktop] run ASan/UBSan (and valgrind on small fits) on medium data with forced streaming, K up to 12 and 8 threads (details in the handover's desktop queue): after the submission.
- [ ] **P3** [claude] move `gt_admixture()` into tidygenclust (`admixture_move.md`): tidypopgen first exports its autosome filter; a tidygenclust release with its own copy comes before tidypopgen deprecates its copy.
- [ ] **P3** [cleanup] delete the article's data and the builds on manica01 (`~/project_temp/claude/tidygenclust/stream/`, about 75 GB) when Andrea no longer needs them.

Backlog (P3, in `handover.md`): `-fprofile-update=single` under covr, the vignette's P comparison as code, P as a matrix or a data.frame (decide), bootstrap standard errors, the remaining speed leads, an EM-based PCA for the SVD start of likelihoods.

**Done**
- #56 merged into `dev` (6604f48): `init = "random"` the default, SVD starts `"svd"` and `"svd_block"` (block SVD as for likelihoods, 3% faster than before for those), 2 Dec 2026.
- `gt_admixture()` re-exported from tidypopgen and listed under ADMIXTURE in the reference index, tools reordered (#54); on `main` (#55), version still 0.2.0. Andrea, 28 Nov 2026.
- Remote checks and fixes for CRAN (#48-#53): win-builder, R-hub with m1-san, UBSan fix, `cran-comments.md`. 28 Nov 2026.
- Examples for the exported functions (#45, #47), on `main` (#46); version still 0.2.0. 28 Nov 2026.
- 0.2.0 on `main` for CRAN: #40 merged into `dev` (#43), CRAN tidypopgen, `dev` into `main` (#44). 28 Nov 2026.
- The benchmark article with streaming reviewed and merged into `dev` (#41, 27 Nov); tidypopgl's prefetch function (tidypopgl#91, 28 Nov); old branches deleted (28 Nov).
- Streaming defaults kept (stream above 0.8 times the memory available, prefetch in pieces of 128 KB, alternation on), and the Q side in chunks for data in memory too (c521e36, 79e21c4). Andrea, 26 Nov 2026.
- Bounds of likelihood estimates: keep `[1e-5, 1 - 1e-5]`, as for genotypes, not NGSadmix's 1e-9 (`admixture_implementation.md`). Andrea, 20 Nov 2026.
- Clean-up: local `radmix_extensions` and untracked `data-raw/radmix/perf_verification/` deleted on laptopX1; `~/tgc_newspeed_work`, `~/tgc_bench_article`, `~/tgc_supfused_work` and `vignettes/articles/data/hgdp/runs` (about 6.4 GB) deleted on manica01. 20 Nov 2026.
- tidypopgl's PR #47 (`radmix_source_speed`: faster source, requires 0.1.5.9006, cross-validation in its vignette) squash-merged into `gl_workflow` (201f29f). Andrea, 19 Nov 2026.
- Version 0.1.5.9006 on `dev` (d889f63), the first with #38's cross-validation and SVD starts for likelihoods; required by tidypopgl's PR #47. Andrea, 19 Nov 2026.
- `radmix_extensions` (merged as #38) deleted on origin and manica01. Andrea, 19 Nov 2026.
