# Benchmark of the stacked admixer branches against `dev` (December 2026)

Whole `gt_radmix()` fits of the four stacked branches that bring
admixer's speed-ups and diagnostics into tidygenclust (`radmix_qn_damp` →
`radmix_hess_f32` → `radmix_nconv` → `radmix_evaladmix`, 0.3.0.9001 to
0.3.0.9004), against `dev` (0.3.0), on the data we usually benchmark:
called genotypes (HGDP, EUR, the AADR set of the Southern Arc article)
and simulated genotype likelihoods. The run was unattended on manica01,
on the night of 7-8 December 2026 (309 fits, none failed). Scripts and raw
results are in `radmix_stack_bench_2026-12/`.

**In short.** On called genotypes the stack makes fits 0.71-0.91 of the
time of 0.3.0 at K = 8-20 on 8 P-cores (median over 5 seeds), and
0.46-0.53 of it on fits where 0.3.0's quasi-Newton steps stall (many
rejected steps: HGDP K = 20 seed 1, EUR K = 16). Summed over all the
genotype fits, B took 0.79 of A's time. At K <= 5 with no rejected step
it costs 1-2% (the end-of-fit optimality check). On the simulated
likelihoods (K = 5) it is neutral (geometric mean 1.01), unlike the
0.49-0.56 measured on 7 December on other simulations. The optima are as
good, run to run and thread to thread results are identical, and memory
is unchanged.

## Design

| build | branch | commit | version | what it adds |
|---|---|---|---|---|
| A | `dev` | 391ec8a | 0.3.0 | (reference) |
| B | `radmix_evaladmix` (top of the stack) | aaaf9da | 0.3.0.9004 | damped QN retries (scales 1, 0.5, 0.25), `GL_CURV_FLOOR = 0` for `gl_curvature = "observed"`, end-of-fit KKT check; float Hessians for called genotypes at K >= 8; `n_conv`; `gt_evaladmix()` |
| C | `radmix_qn_damp` | 9f011b9 | 0.3.0.9001 | the damped retries, curvature floor and KKT check only |

C runs only where it can differ from B (called genotypes at K >= 8), so
that B/C separates the float Hessians from the damping. `n_conv` and
`gt_evaladmix()` are off by default and not timed. A smoke run checked
that B and C give bit-identical Q on genotypes at K = 5 and on
likelihoods, and that A and C do at K = 8 when no step is rejected.

Choices (Andrea, 7 Dec 2026, from Claude's plan): our usual cases only,
not admixer's own benchmark set; keep C; run it overnight. Seeds: 5 on
the main cases, 3 on the slower ones, 1 (repeated) on the variants, to
fit in one night (the run took 2 h 27 min).

### Data (`make_data_gt.R`, `make_data_gl.R`)

| name | individuals x loci | what |
|---|---|---|
| `hgdp` | 1,043 x 130,943 | `hgdp_bench`, the set of the HGDP benchmark article |
| `eur` | 379 x 54,051 | OpenADMIXTURE.jl's `EUR_subset` |
| `aadr_full` | 5,242 x 379,851 | the ADMIXTURE set of tidygenf's Southern Arc article (4,949 pseudohaploid, 293 diploid), rebuilt from its chunks `pseudohaploid` and `prune` |
| `aadr_sub` | 1,000 x 100,000 | random individuals and loci of `aadr_full` (seed 1; 930 pseudohaploid) |
| `gl_d0.5`, `gl_d1`, `gl_d2`, `gl_d4`, `gl_dmix` | 1,000 x 100,000 | likelihoods (`gl_tibble`): Balding-Nichols genotypes from K = 5 (Fst 0.1, Dirichlet(0.5) ancestry, 1% missing), Poisson reads at mean depth 0.5, 1, 2, 4, or per individual uniform in [0.5, 4]; error 0.01 |

`aadr_full` needed tidypopgen 1.1.0.9017 (tidygenf's library) to
LD-prune pseudohaploid data; 1.1.0 refuses. The fits themselves ran with
tidypopgen 1.1.0 (CRAN).

### Protocol

- Builds: `R CMD INSTALL --preclean` of `git archive` copies, default R
  flags (`-O2`, checked with the benchmarking skill's `check_build.sh`),
  each in its own library, over a dependency library with tidypopgen
  1.1.0, RcppArmadillo 15.8.0-1, sf 1.1-4 and tidypopgl `dev` (0dc9a1e,
  0.2.0.9014). R 4.5.2, GCC 13.3.0, manica01 (i9-13900, P-cores 0-7,
  E-cores 8-23).
- One R process per fit (`fit_one.R`), pinned by `bench.sh`: 8P =
  cores 0-7, 8 threads; 1P = core 2; 8E = cores 8-15; all24 = cores 0-23,
  24 threads (`OMP_PROC_BIND=close OMP_PLACES=cores
  OPENBLAS_NUM_THREADS=1`). Only the `gt_radmix()` call is timed.
- Within a case the builds alternate (A B C, then C B A, ...), and the
  first seed runs a second time in the opposite order (the run-to-run
  noise). Defaults unless the case says otherwise: `rtol = 1e-8`, random
  start, `n_em_iter = 5`, `n_qn = 3`.
- Measures (`summarise.R`): median time over the seeds, the ratio to A
  for the same seed, time per iteration, rejected and damped QN steps,
  the log-likelihood difference to A, hits (seeds within
  max(1, 1e-7 |LL|) of the best log-likelihood of the case; at `rtol =
  1e-8` fits of the same basin stop a few units apart) and admixer's
  expected time to the best (mean time / hit rate).
- The run (`run_desktop.sh`) waited for an idle machine (22:18), then
  ran the phases with a settling pause between them. No other job ran;
  the 1-minute load before each fit is that left by the previous fit
  (at most 8.2 on 8P, 20 after the 24-thread fits).

## Results

### Called genotypes

8 P-cores unless stated; A in seconds (median over seeds); ratios paired
by seed, median; rejected = median rejected QN steps per fit, A / B / C.
Full table with ranges: `radmix_stack_bench_2026-12/results/summary.md`.

| case | seeds | A (s) | B/A | C/A | B/A per iteration | rejected A / B / C |
|---|---|---|---|---|---|---|
| HGDP K = 3 | 5 | 2.28 | 1.009 | | 1.018 | 0 / 0 |
| HGDP K = 5 | 5 | 4.62 | 1.015 | | 1.016 | 0 / 0 |
| HGDP K = 8 | 5 | 6.81 | 0.913 | 1.008 | 0.913 | 0 / 0 / 0 |
| HGDP K = 10 | 5 | 12.28 | 0.872 | 0.966 | 0.916 | 8 / 1 / 1 |
| HGDP K = 15 | 5 | 17.38 | 0.820 | 0.991 | 0.840 | 1 / 0 / 0 |
| HGDP K = 20 | 5 | 32.48 | 0.714 | 0.875 | 0.789 | 8 / 0 / 0 |
| HGDP K = 5, 1 core | 1 | 33.63 | 1.019 | | 1.019 | 0 / 0 |
| HGDP K = 10, 1 core | 1 | 97.63 | 0.857 | 0.934 | 0.960 | 15 / 7 / 6 |
| HGDP K = 10, 8 E-cores | 1 | 38.37 | 0.816 | 0.948 | 0.915 | 15 / 7 / 6 |
| HGDP K = 20, 8 E-cores | 1 | 138.32 | 0.463 | 0.616 | 0.701 | 32 / 0 / 0 |
| HGDP K = 10, 24 cores | 1 | 9.56 | 0.852 | 0.968 | 0.955 | 15 / 7 / 6 |
| HGDP K = 20, 24 cores | 1 | 37.62 | 0.470 | 0.622 | 0.711 | 32 / 0 / 0 |
| HGDP K = 5, 5-fold CV | 1 | 12.50 | 1.023 | | 1.023 | 0 / 0 |
| HGDP K = 10, 5-fold CV | 1 | 26.26 | 0.879 | 0.981 | 0.985 | 15 / 7 / 6 |
| HGDP K = 5, `svd_block` | 1 | 3.95 | 1.001 | | 1.001 | 0 / 0 |
| HGDP K = 10, `svd_block` | 1 | 7.38 | 0.949 | 1.008 | 0.949 | 0 / 0 / 0 |
| EUR K = 3, 1 core | 3 | 3.59 | 0.986 | | 1.017 | 2 / 0 |
| EUR K = 4, 1 core | 3 | 5.23 | 0.974 | | 1.017 | 3 / 0 |
| EUR K = 12 | 3 | 16.59 | 0.762 | 0.914 | 0.972 | 172 / 34 / 47 |
| EUR K = 16 | 3 | 30.54 | 0.531 | 0.489 | 0.899 | 196 / 36 / 28 |
| AADR sub K = 5 | 5 | 15.71 | 0.971 | | 1.024 | 15 / 2 |
| AADR sub K = 8 | 5 | 11.61 | 0.961 | 0.996 | 0.961 | 4 / 0 / 0 |
| AADR full K = 8 | 3 | 252.56 | 0.908 | 0.928 | 0.943 | 4 / 0 / 0 |

The single-seed cases use seed 1, which is a hard seed at K = 10 and 20
(15 and 32 rejected steps in A, against medians of 8 and 8 over five
seeds): their larger gains on 8 E-cores and 24 cores come mostly from
the seed, not the cores (8P, seed 1, K = 20: 0.509).

Where the gain comes from (per fit, all genotype cases):

| fits | n | B/A median (geometric mean) | C/A median (geometric mean) |
|---|---|---|---|
| K < 8, no step of A rejected | 12 | 1.016 (1.021) | |
| K < 8, A rejects steps | 12 | 0.973 (0.871) | |
| K >= 8, no step of A rejected | 9 | 0.913 (0.917) | 1.008 (1.007) |
| K >= 8, A rejects steps | 32 | 0.818 (0.742) | 0.927 (0.838) |

- **Float Hessians** (B against C, time per iteration, median by seed):
  0.91 at K = 8, 0.88 at K = 10, 0.83 at K = 15, 0.82 at K = 20 on 8
  P-cores; 0.75-0.83 on E-cores and 24 cores; 0.95-0.98 on the AADR
  (pseudohaploid), in line with the per-pass numbers of 7 Dec
  (`radmix_performance.md`).
- **Damped retries** (C against A): no change when no step is rejected
  (C/A 1.008); otherwise fewer rejected steps and fewer iterations,
  hence 0.93 at the median and 0.49-0.62 on stalled fits. EUR K = 12 and
  16 are the extreme: A rejects 172 of 218 and 196 of 257 steps, B 34 of
  171 and 36 of 161 (64 and 70 accepted after damping).
- **The cost**: when nothing is rejected and K < 8, B is 1-2% slower (12
  fits: HGDP K = 3, 5, CV, 1 core): the KKT check is one extra pass at
  the end, about 1 pass in 80 at K = 5.

### Genotype likelihoods (K = 5, 8 P-cores, 3 seeds)

| depth | B/A, `complete` | B/A, `observed` | A: observed / complete | rejected A / B, complete | rejected A / B, observed |
|---|---|---|---|---|---|
| 0.5 | 1.027 | 0.947 | 0.861 | 3 / 3 | 4 / 0 |
| 1 | 0.946 | 0.945 | 0.676 | 6 / 2 | 0 / 0 |
| 2 | 1.097 | 1.107 | 0.589 | 9 / 3 | 0 / 0 |
| 4 | 1.039 | 0.985 | 1.030 | 2 / 0 | 0 / 0 |
| 0.5-4 | 1.069 | 0.992 | 0.796 | 3 / 2 | 0 / 0 |

- The stack is neutral here: B/A 0.95-1.11, geometric mean 1.01 (0.84
  on genotypes). These fits are short (3-6 s, 15-25 iterations) and
  reject few steps, so the damping has little to save, and a damped
  retry that fails costs its extra passes (B/A per iteration 1.03-1.13
  with `complete`). The repeat noise of these short fits reaches 9%.
- Where A did get stuck, B gained as on genotypes: `gl_d0.5` `complete`
  seed 1 (A rejected 34 of 51 steps; B 13 of 36, 0.84 of the time) and
  `gl_d1` `complete` seed 1 (A 17 of 32; B 4 of 25, 0.81). The other 28
  fits took 13-25 iterations with at most 10 rejected steps, and B/A
  scattered between 0.89 and 1.19: one iteration more or less is 5-7% of
  these 3-6 s fits. The float Hessians do not apply to likelihoods, so
  the damping is the only source of gain there.
- `gl_curvature = "observed"` is faster than `"complete"` in both builds
  (A: 0.59-0.86 of the time, except at depth 4), with the same optima.
- Q is equally accurate in A and B (RMSE to the true Q: 0.030 at depth
  0.5, 0.020 at 1, 0.015 at 2, 0.012 at 4, 0.015 mixed).
- On 7 Dec, the damping gave 0.56 (`complete`) and 0.49 (`observed`) on
  other simulations of K = 5 at the same depths, where the baseline's
  `complete` fits rejected 1,658 steps in all (here A's 15 `complete`
  fits reject 110). Those 7 Dec simulations are now documented in full in
  `radmix_gl_simulations.md`: they simulated **true `K = 3`**
  (`radmix_simulate_admixed(400, 50000, k = 3)`) and fitted **overspecified
  `K = 5`** (whereas here true `K = 5` was fitted at well-specified `K = 5`;
  at well-specified `K = 3`, the 7 Dec suite was also neutral at 0.95–1.06×).
  Both suites agree: the gain is real whenever fits stall (overspecified `K`
  or hard seeds, just as on `EUR K = 12, 16` above).

### Quality of the optima

- Log-likelihoods of B are within a fraction of a unit of A's on the
  same seed, except where the two take different basins (HGDP K = 20 seed
  4: B 24,313 units lower; AADR sub K = 5 seed 3: B 7,034 lower, while A
  needed 146 iterations and 57 s there; EUR K = 12: B 943 units higher at
  the median, A failing to reach the best in 3 of 3 seeds).
- Hits (seeds reaching the best of the case) are equal for A and B in
  all cases but three: HGDP K = 20 A 1/5, B 0/5 (C 1/5); AADR sub K = 5
  A 4/5, B 3/5; EUR K = 12 and 16 A 0/3, B 1/3. With 3-5 seeds this is
  path randomness, not a difference between builds. Expected time to the
  best, B/A, is 0.76-0.95 in most cases.
- The KKT check (max projected gradient, B) gives a median of 0.004 for P
  and 4e-5 for Q, at most 0.12 and 0.004; C reports P = 1 on AADR full
  seed 3. There is no threshold yet for what counts as not optimal.

### Noise, threads and memory

- Repeats of a seed in the same build: median difference 1.2%, 90% 4.0%,
  max 9.0% (a 5 s likelihood fit); identical log-likelihoods in 78 of 78.
- Q is identical across 1 core, 8 P-cores, 8 E-cores and 24 cores for
  each build at K = 5, 10 and 20 (seed 1).
- Peak memory (VmHWM) is the same in A, B and C (307-487 MB on HGDP,
  2.3 GB on AADR full, 560 MB on likelihoods).

### Against fastmixture2 (laptop, indicative)

A quick run on laptopX1gen14 (Intel Core Ultra 7 355, 8 Dec 2026, 04:37
to 04:50; laptop timings are indicative only): HGDP K = 10 on the 4
P-cores (cores 0-3, 4 threads), A and B (rebuilt there with GCC 15.2,
`-O2`) against fastmixture2 2.3.0 (PyPI wheel), 5 seeds from random
starts and 3 from SVD starts (fastmixture2's default), builds alternated,
seed 1 repeated (repeats within 2%). Whole-process wall times (R or
Python start, reading the data, the fit), median (min-max):

| start | A (0.3.0) | B (stack) | fastmixture2 | seeds at the best optimum, A / B / F | expected time to the best, A / B / F |
|---|---|---|---|---|---|
| random | 29.1 s (20.1-32.8) | 20.3 s (17.5-28.8) | 19.9 s (16.7-25.9) | 3/5, 3/5, 5/5 | 44.5, 36.5, 20.6 s |
| SVD | 18.1 s (17.5-18.5) | 17.2 s (16.6-19.8) | 12.6 s (12.2-12.8) | 3/3, 3/3, 3/3 | 18.0, 17.9, 12.5 s |

- All three reach the same best optimum (fastmixture2 stops 0.05-0.3
  units higher, by its tighter criterion). From random starts, seeds 2
  and 3 take A and B (same starts) to optima 67,604 and 117,773 units
  lower; fastmixture2's 5 random starts all reach the best. (manica01's
  3/5 at K = 10 is the same five starts: the start depends only on the
  seed, and the fits are thread-invariant.) The next section shows that
  this difference is the luck of the starts.
- B/A paired by seed: 0.87 (random), 0.95 (SVD), as on manica01.
- From an SVD start, `gt_radmix()` spends about 9 s on its start
  (`gt_pca()` and three ALS solutions; 10.0-10.6 s with one iteration)
  and about 7 s on 9 iterations; fastmixture2 spends 4.0 s on its start
  (SVD and ALS on a subset of 50,000 loci, then 16 iterations on that
  subset) and 7.8 s on 13 iterations. The iterations take the same time;
  the start is twice as slow.
- Peak memory: fastmixture2 196-208 MB (2-bit genotypes); `gt_radmix()`
  383 MB (random) and 581 MB (SVD).

Scripts and results: `radmix_stack_bench_2026-12/laptop_fm2/`.

### Why fastmixture2 looked faster from random starts: the starts

Both programs fitted from the same starting values (laptopX1gen14, 8 Dec
2026, 06:11-06:33, same settings as above; Andrea asked why fastmixture2
was faster from random starts):

- **E1:** fastmixture2's own random starts, seeds 1-10 (recreated in
  Python: `default_rng(seed)`, P then Q uniform, clipped, Q normalised;
  `gt_radmix()` gives the same starting log-likelihood to the last
  digit, so both count the same allele), fitted by fastmixture2 and by B
  through `init_q`/`init_p` (no EM priming in either).
- **E2:** `gt_radmix()`'s own starts after its 5 EM steps, seeds 1-5
  (`max_iter = 0`; 1,910 of 1.3 million frequencies clipped to [1e-5,
  1 - 1e-5] as fastmixture2 requires), fitted by B and by fastmixture2
  through `--resume` with a checkpoint.

| | starts | same optimum in both | starts reaching the best, B / F | B/F wall time, median (min-max) |
|---|---|---|---|---|
| E1 | fastmixture2's, raw | 10 of 10 | 8/10, 8/10 | 0.98 (0.85-1.35) |
| E2 | `gt_radmix()`'s, after EM | 5 of 5 | 3/5, 3/5 | 1.02 (0.95-1.06), 4 starts |

- The start decides the optimum: in all 15 starts both programs end at
  the same one (within 0.4 units), including the four that lead to worse
  optima (fastmixture2's seeds 9 and 10, `gt_radmix()`'s seeds 2 and 3).
  fastmixture2's 5/5 in the benchmark was luck: its seeds 9 and 10 fail
  too. 2 failures in 5 against 2 in 10 says nothing about the two ways
  of drawing starts.
- From the same start they take the same time. fastmixture2 needs more
  iterations (median 34.5 against 25.5 in E1) at about 0.55 s each,
  against about 0.7 s (float32 statistics while far from the optimum,
  2-bit genotypes).
- The laptop suspended during fastmixture2's E2 fit of seed 2 (wall 470 s
  at 18% CPU; its own optimiser time is 23.8 s): its result is kept, its
  time is not.
- Not tested: whether `gt_radmix()`'s 5 EM steps change which optimum a
  start reaches (a paired test: the same seeds with `n_em_iter = 0` and
  5, about 20 seeds).

Scripts and results: `radmix_stack_bench_2026-12/laptop_fm2/starts/`.

## Reproduce

On manica01, `~/project_temp/claude/tidygenclust/bench_stack/` holds the
source copies (`src/`), libraries (`libs/`), data (`data/`), scripts and
results. From scratch: install A, B and C from `git archive` copies into
`libs/A`, `libs/B`, `libs/C` and the dependencies into `libs/deps`; build
the data with `make_data_gt.R` and `make_data_gl.R <data dir> <name>
<depth> <seed>` (seeds 11-15 for depths 0.5, 1, 2, 4, 0.5-4); then
`bash bench.sh <phase>` for one phase, or `run_desktop.sh` (systemd user
unit) for all of them unattended; then `Rscript summarise.R <results dir>
<data dir>`. The scripts' only change after the run is a lint clean-up
(no change in what they compute; `summarise.R` reproduces `cases.csv`).

## Open questions

- **More seeds on the multimodal cases** (HGDP K = 20, AADR sub K = 5 and
  8, EUR K = 12 and 16): about 20 seeds each, A and B, to tell whether
  the stack changes how often fits reach the best optimum. About 1 h on 8
  P-cores.
- **The hard likelihood suite with the final builds**: the 7 Dec suite
  (`radmix_gl_simulations.md`: true K = 3 fitted at K = 5, 400 x 50,000)
  ran prototype builds (`scale2`, `scale2_gl0`) with 2 seeds. At K = 5
  those fits land in different optima: the log-likelihood difference to
  0.3.0 per depth ranges from -888 to +1,021 units, so the times compare
  fits that end in different places, and the mean of +195 is not
  evidence of better optima. Rerun it with A and B, about 10 seeds, and
  compare hits and expected time to the best, as for the genotypes.
- **The KKT check**: it costs 1-2% at small K with nothing rejected. Keep
  it always on, run it only with `verbose = TRUE`, or make it an option?
  Its values also need a scale (what counts as not converged).
