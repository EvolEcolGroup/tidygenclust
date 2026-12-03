# Clean-up before CRAN (December 2026)

## 1. Summary

A clean-up of the whole package before its CRAN submission, asked by
Andrea on 2 December 2026: inline comments, dead code, simplifications that
keep results identical, and shorter, accurate roxygen. It was done on five
branches from `dev` at c564864, one per area (67 commits), then merged
into the branch `cleanup` (merge commits, so every hash below is kept):

| branch | area | commits | tip |
|---|---|---|---|
| `cleanup_radmix_r` | R layer of `gt_radmix()` | 16 | 94e8906 |
| `cleanup_radmix_kernels` | C++ kernels, genotype access, likelihood source | 9 | dd7e931 |
| `cleanup_radmix_solvers` | C++ fit loop, QP, quasi-Newton, projections, ALS, block SVD, exports, Makevars | 11 | ccaeb4f |
| `cleanup_clumppling` | `gt_clumppling()`, its methods and plots | 15 | 5b4979c |
| `cleanup_tools` | external tools, installers, utilities, DESCRIPTION, README, vignettes | 16 | 9077f9f |

The clean-up changes no results: the full suite, 25 seeded scenarios of
`gt_radmix()` and `gt_clumppling()` and 23 of `gt_fastmixture()` give
results identical to `dev`. On `cleanup`, Andrea then chose (3 Dec 2026)
five fixes of behaviour found during the clean-up (each with a test and a
NEWS item), a `static_assert` in the kernels, and the removal of three
leftovers of `data-raw/` (section 5, "Decided by Andrea"). Section 6 lists
what is left: a few behaviour questions, code kept on purpose, hot-path
leads that need benchmarks, and minor items.

## 2. Verification

All runs on manica01, packages installed at -O2 (`R CMD INSTALL
--preclean`), tests on the E-cores, tidypopgen 1.1.0 from CRAN.

| check | `dev` (c564864) | each branch | the five merged |
|---|---|---|---|
| full suite (`NOT_CRAN=true`) | 4012 passed, 0 failed, 0 warnings; ADAMIXTURE tests skipped (not installed) | same, on every branch (by fixer and verifier) | 4012 passed, 0 failed, 0 warnings (181 s) |
| identity scenarios (25, `identical()`) | deterministic (two runs identical) | 0 of 25 differ | 0 of 25 differ |
| `gt_fastmixture()`, real fastmixture (23 scenarios) | | 22 identical; the 2-thread run differs by 1.5e-12, as `dev` against itself | |
| disassembly of the kernels | | identical (`cleanup_radmix_kernels`); only struct offsets (`cleanup_radmix_solvers`) | |
| `lintr::lint_package()` (package installed) | | no lints | no lints |
| `R CMD check --as-cran` (`NOT_CRAN=true`) | 2 NOTEs: new submission; `-mno-omit-leaf-frame-pointer` (manica01's R) | same (`cleanup_tools`) | same 2 NOTEs; examples (with `--run-donttest`), tests, vignettes OK |
| `R CMD check --as-cran` (CRAN mode) | | 2 NOTEs (`cleanup_tools`) | same 2 NOTEs; tests OK (64 s) |
| roxygen reproduces `man/` | yes | yes | yes |

The clean-up commits add no test; two remove test code that duplicated a
helper (91c6c74) or an alias (741ca96), with the same expectations. The
five fixes on `cleanup` add 25 expectations (4037 passed), each test
checked to fail on the code before its fix; the identity scenarios are
still identical to `dev`. On the tip of `cleanup`
(f952e8e, manica01, 3 Dec 2026): full suite 4037 passed, 0 failed, 0
warnings; 0 of 25 identity scenarios differ; no lints; `R CMD check
--as-cran`, with `NOT_CRAN=true` and in CRAN mode: the 2 NOTEs of `dev`,
plus "unable to verify current time" (the check could not reach its time
server; the clocks of the machines agree).

## 3. How it was done

One fixing agent per area, each on its own branch and worktree, with
builds and tests only on manica01 (`desk.sh`: copy, install in its own
library, test, identity scenarios). Documentation was regenerated without
compiling (roxygen with sourced R code and the datasets loaded), which
reproduces `man/` on `dev`. Hot paths were limited to comments and dead
code. Each branch was then checked by a separate verifying agent, commit
by commit, against `dev`: behaviour, callers of removed code (also in
`data-raw/`, the articles and tidypopgl), comments and roxygen against the
code, generated files, the full suite and the identity scenarios. Their
findings went back to the fixers (four follow-up commits, rechecked). The
orchestrator then merged the five tips in a scratch worktree and ran the
checks of the last column.

## 4. Changes in behaviour to check before merging

The clean-up itself intends none. Internal changes that a caller outside
the package could see:

- `radmix_cv()` no longer returns `fold_cv` and `fold_n`, and
  `clumppling_extract_modes()` no longer returns `modes` (internal, nothing
  read them).
- `gt_fastmixture()` builds its python arguments once (identical results).
- `bigstatsr` is no longer in Suggests (still in LinkingTo; only
  `data-raw/` and the articles' scripts use it, through tidypopgen).
- `inst/python/env_osx.yml` removed (nothing read it).

The fixes decided by Andrea change behaviour on purpose:

- `gt_radmix()` no longer warns "cannot open file" where a cgroup memory
  file is missing (root cgroup, cgroup v1).
- The options `tidygenclust.radmix_stream` (now `TRUE`, `FALSE` or `NULL`,
  anything else an error) and `tidygenclust.radmix_chunk_mb` (a numeric
  `NA` now gives the intended error; `Inf` still means one chunk).
- `gt_clumppling()`'s message on row sums states the tolerance applied
  (about 1.1e-5 by default; the check is unchanged);
  `subset_gt_clumppling(indivs = integer(0))` is an error; the `group`
  message of `autoplot()` speaks of the individuals of the object.
- `gt_adamixture()` and `gt_fastmixture()` reject flags that are not `TRUE`
  or `FALSE` before starting python.

## 5. Fixes by area

### R layer of `gt_radmix()` (`cleanup_radmix_r`)

- [ ] `9e3e949` · `gt_radmix_data()` — optional `prefetch` and `locus_bytes` undocumented; two wrong statements *[docs]*
- [ ] `289dc46` · `gt_radmix()` — roxygen 590 → 475 lines, implementation details and benchmark numbers dropped, missing restrictions stated *[docs]*
- [ ] `fbe0ea9` · `gt_radmix()` — `show_loci(x)` read three times *[simplification]*
- [ ] `5d44e95` · `gt_radmix()` — comments for the remaining steps *[comments]*
- [ ] `dc78357` · `radmix_fit()`, `radmix_cv()`, `radmix_set_cv()`, `radmix_svd_start()` — `data` described as `radmix_prepare()`'s only *[docs]*
- [ ] `72ddc2f` · `radmix_fit()` — `as_double_matrix()` redundant (Rcpp converts) *[dead code]*
- [ ] `501a390` · `radmix_cv()` — unused `fold_cv`, `fold_n` *[dead code]*
- [ ] `1fc0ac7` · `radmix_prepare()`, `radmix_set_cv()` — stale comments (code256, seed check) *[comments]*
- [ ] `0854476` · `radmix_stream_mode()`, `radmix_cgroup_available()` — comments *[comments]*
- [ ] `a4ae076` · block SVD factors, scores and start — comments *[comments]*
- [ ] `91c6c74` · test_radmix_stream.R — local copy of `radmix_ref_start()` *[simplification]*
- [ ] `c5f6662` · test_radmix_svd.R — stale comment *[comments]*
- [ ] `bee1651` · test_gt_radmix.R — broken comment *[comments]*
- [ ] `2dc64bb` · `gt_radmix()` — allowed values of `n_folds`, `max_iter` *[docs]*
- [ ] `dbc973b` · `svd_scores` — `"least_squares"` costs two passes, not one *[docs]*
- [ ] `94e8906` · `gt_radmix()` — wording from the verification *[docs]*

### C++ kernels (`cleanup_radmix_kernels`)

- [ ] `01d12f4` · `chunk_blocks()` — stale forward declaration *[dead code]*
- [ ] `14fa89c` · `loglik_slice_q()` — `RADMIX_FUSED_LL_NOINLINE` benchmark variant *[dead code]*
- [ ] `d2d3119` · radmix_kernels.cpp — comments for the passes in chunks, stale ones fixed *[comments]*
- [ ] `d2e3fa3` · radmix_kernels.h — stale references; test entry points marked *[comments]*
- [ ] `6a3e9e1` · radmix_geno_access.h — comments completed and corrected *[comments]*
- [ ] `df59eae` · radmix_gl_source.h — comments (interface unchanged) *[comments]*
- [ ] `d866599` · radmix_gl_source.cpp — comments *[comments]*
- [ ] `741ca96` · test_radmix_kernels.R — header comment, alias dropped *[comments]*
- [ ] `dd7e931` · kernels — comments corrected after verification (chunk cap, `q_segments()` example, CV mask) *[comments]*

### C++ driver and solvers (`cleanup_radmix_solvers`)

- [ ] `13d10d7` · `QPWork::K`, `SecantPairs::n_qn` — members nothing reads *[dead code]*
- [ ] `acf9ea2` · radmix_quasi_newton.cpp — unused `<cmath>` *[dead code]*
- [ ] `ef627a3` · radmix_exports.cpp — comments on callers and data *[comments]*
- [ ] `750a205` · radmix_projections.h — supervised Q among the uses *[comments]*
- [ ] `5372dcf` · radmix_als.cpp — also `"svd_block"` and likelihoods *[comments]*
- [ ] `4e4a1b2` · radmix_block_svd.cpp — comments for the passes *[comments]*
- [ ] `46bb0ee` · `radmix_fit_cpp()` — data may be a likelihood source *[comments]*
- [ ] `1883a88` · radmix_qp_sweep.h — call path of the solver *[comments]*
- [ ] `277e08c` · Makevars, Makevars.win — what each flag is for *[comments]*
- [ ] `e088f25` · `qn_step()` — three passes, not two *[comments]*
- [ ] `ccaeb4f` · Makevars, Makevars.win — wording from the verification *[comments]*

### `gt_clumppling()` (`cleanup_clumppling`)

- [ ] `954374a` · `clumppling_detect_communities()` — unreachable fallback *[dead code]*
- [ ] `3ea1816` · `clumppling_extract_modes()` — unused element `modes` *[dead code]*
- [ ] `306d86b` · `clumppling_run()` — `cd_res_list` read as `cd_res` *[simplification]*
- [ ] `e3ac00c` · clumppling comments — impossible example name, MCL's origin *[comments]*
- [ ] `afaca66` · `subset_gt_clumppling()` — one-line check of `indivs` *[simplification]*
- [ ] `605ca44` · `tidy.gt_clumppling()` — stale TODOs *[comments]*
- [ ] `3412f17` · `tidy.gt_clumppling()` — roxygen *[docs]*
- [ ] `0c3aa06` · `autoplot.gt_clumppling()`, `plot_q()` — redundant `paste0()`, stray comma *[simplification]*
- [ ] `bfe7303` · `plot_q()` — arguments described wrongly *[comments]*
- [ ] `258af7e` · `autoplot.gt_clumppling()` — roxygen *[docs]*
- [ ] `52bd5b7` · `gt_clumppling()` — roxygen: short parameters, sections, references *[docs]*
- [ ] `c476037` · `subset_gt_clumppling()` — roxygen *[docs]*
- [ ] `c7546a2` · test_gt_clumppling.R — stale comment *[comments]*
- [ ] `5425b69` · `gt_clumppling()` — comments *[comments]*
- [ ] `5b4979c` · clumppling — corrected after verification (`mode_stats` version, edge weights) *[docs]*

### External tools and package level (`cleanup_tools`)

- [ ] `cea7da5` · inst/python/env_osx.yml — read by nothing *[dead code]*
- [ ] `a4a088d` · py_rfastmixture.py — commented-out code, unused imports *[dead code]*
- [ ] `ed7ec7d` · `gt_fastmixture()` — namespace built twice, four result paths *[simplification]*
- [ ] `a39dd7c` · `gt_fastmixture()` — comments *[comments]*
- [ ] `341bd8e` · `gt_fastmixture()` — roxygen against fastmixture 1.3.0; published reference *[docs]*
- [ ] `e53d150` · `gt_adamixture()` — roxygen *[docs]*
- [ ] `d7a06a3` · `tgc_tools_version()` — title said "Print" *[docs]*
- [ ] `384e90c` · tgc_tools_install.R — wrong comments on conda and brew *[comments]*
- [ ] `7fc73b8` · installers — roxygen shorter and accurate *[docs]*
- [ ] `652a249` · `capeverde_pops` — format and reference *[docs]*
- [ ] `80fb526` · DESCRIPTION — `bigstatsr` unused in Suggests *[dead code]*
- [ ] `2c0934c` · .Rbuildignore — anchored patterns *[simplification]*
- [ ] `23ac6c3` · README, vignette, articles — old title of the benchmark article *[docs]*
- [ ] `b1edaf9` · utils.R, tidygenclust-package.R — comments *[comments]*
- [ ] `9f9a89f` · tests of the external tools — trailing commas, redundant osx check *[simplification]*
- [ ] `9077f9f` · tools — corrected after verification (brew/OpenMP comment, `tole`, doi) *[docs]*

### Decided by Andrea (on `cleanup`, 3 Dec 2026)

- [ ] `a8ec91a` · data-raw — `new_fastmix/`, `R-CMD-check.yaml`, `notes_on_installing_admixture_on_osx` removed *[dead code]*
- [ ] `638f683` · py_rfastmixture.py — the GPL modification notice runs to December 2026 *[licence]*
- [ ] `a9d2bdb` · `radmix_cgroup_available()` — spurious "cannot open file" warning from `gt_radmix()` *[bug fix, test]*
- [ ] `c8ebeb9` · `radmix_stream_mode()` — the two streaming options checked *[bug fix, test]*
- [ ] `282670e` · `clumppling_validate_q()`, `subset_gt_clumppling()`, `autoplot.gt_clumppling()` — tolerance in the message, empty `indivs`, `group` message *[bug fix, test]*
- [ ] `21a7089` · `gt_adamixture()`, `gt_fastmixture()` — flags checked *[bug fix, test]*
- [ ] `006fb2c` · radmix_kernels.cpp — `static_assert(TILE_J % HB_L == 0)` for custom `RADMIX_TILE_J` *[safety, no test]*
- [ ] `f952e8e` · DESCRIPTION, NEWS.md — version 0.2.0.9002 and the NEWS item of the clean-up *[version]*

The five fixes were checked by a separate agent (each test fails on the
code before its fix; valid inputs give the same results as before, e.g.
260 combinations of the streaming options; the `static_assert` leaves the
generated code byte-identical): no problems.

## 6. Findings not fixed

### Decision needed

- **Decision needed:** `gt_fastmixture(chunk = 8192)`, while fastmixture
  1.3.0's command line defaults to 4096: deliberate? Document or align.
- **Decision needed:** with one block given (`init_p` and `fix_p`, a
  projection), EM priming updates both blocks from a random start and the
  given block replaces its own after EM (radmix_fit.cpp, lines 196-231),
  as in OpenADMIXTURE.jl. Setting it before EM might save iterations, but
  changes results.
- **Decision needed:** the cost and performance of the best and major
  pairs in `clumppling_align_across_k()` (`summarise_pairs()`, about 35
  lines, and `clumppling_cost_membership_sep()`) are computed but never
  read: a faithful port of python's summaries, kept in the November
  simplification too.
- **Decision needed:** `inst/env_snapshots/` keeps five monthly snapshots
  per environment and the cron workflow adds one a month; only the latest
  is read by default, so the package grows.
- **Decision needed:** `tidygenclust.radmix_chunk_mb = Inf` is accepted
  (one chunk); a tiny positive value (`1e-7`) passes the R check and then
  stops in the C++ code with "'chunk_bytes' must be positive".
- Kept, as decided: the benchmark-only switches of the kernels
  (`RADMIX_TILE_J`, `RADMIX_MIN_Q_TASKS`, `RADMIX_OMP_SCHEDULE`,
  `RADMIX_HESS_BLOCK_MIN_K`) and the data elements `stream_prefetch`,
  `stream_zigzag` (set only by `data-raw/radmix/stream/bench_fit.R`),
  now with the `static_assert` above.

### Minor, kept

- `project_q()`/`project_p()` take an `eps` always left at its default;
  `clumppling_mcl()` arguments are never set; `clumppling_prepare_q_list(tolerance)`
  is never passed; `clumppling_cost_to_adj(norm)` and `repr_modes` are
  used by tests only; the projection branches of py_rfastmixture.py are
  unreachable (upstream's shape); `GenoView::cv_visible_hash()` could be
  private; `radmix_q_segments_cpp()` (test only) casts doubles to `size_t`
  unchecked; `radmix_ref_inputs()` returns the same object as `dat` and
  `geno`; the input set-up of `gt_adamixture()` and `gt_fastmixture()` is
  duplicated (about 40 lines), and the default versions of the tools are
  written twice; `-Wcast-function-type` (only with `-Wextra`) on the
  `DL_FUNC` casts, as in Rcpp's own headers.

### Hot paths (need benchmarks)

- radmix_kernels.cpp: the sums of segment partials repeated in `q_side()`
  and `q_side_stream()`, the choice of `accum` in three places, the chunk
  and prefetch loop in `p_side()` and `sum_slices()`, three near-identical
  decode loops in `slice_geno()`, the batched product shared by
  `loglik_slice_impl()` and `loglik_gl_slice()`.
- `qn_step()`: writing the point and projecting it in one pass.
- `radmix_svd_lsq_cpp()`: counting the loci with data in the
  accumulation pass (`"least_squares"` would cost one pass instead of two).

### CRAN

- The four installer examples use `\dontrun{}` (they install software
  from the internet): worth a line in `cran-comments.md`.
