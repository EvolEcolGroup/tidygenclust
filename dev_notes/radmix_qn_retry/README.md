# Damped midpoint retry for rejected quasi-Newton steps (`qn3_ret1`)

> **Superseded (2026-12-07):** benchmarked against `scale2` (2× scaled step
> damping from `x1`, adapted from `admixer`) and `GL_CURV_FLOOR = 0.0` on
> `manica01`. `scale2` beat `mid1`/`mid2` on both genotypes and GLs and was
> implemented in `radmix_qn_damp` (`0.3.0.9001`). See
> `dev_notes/radmix_gl_simulations.md` for the hard GL simulation suite and
> full results.

Prototype saved on 2026-12-06 from the Anderson Acceleration / ZAL screening on
`manica01` (base `dev` commit `17b66f5`).

## What `qn3_ret1.patch` does

When `qn_step()` returns a candidate `x_qn` whose log-likelihood does not
improve on `ll_prev`, instead of falling back directly to `x2`, the patch tries
one damped midpoint `0.5 * (x_qn + x2)` (convex combination of two feasible
points, so no projection is needed; fixed blocks and supervised references are
restored). When `x_qn` is accepted on the first try, the code path and results
are bit-identical with zero overhead.

## Screening results (2026-12-05, `manica01`, E-cores, 8 threads)

Measured in `sweep_round2.csv` (indicative E-core times; full P-core benchmark
still to run, especially on genotype likelihoods across depths 0.5x–4x,
complete and observed curvature, multiple seeds and K values):

- `GL_d2_K5_obs` (overspecified K=5 on depth-2 GLs, where `dev` rejected 114/125
  QN steps): **0.76x passes / 0.77x time** (478 vs 625 passes, 39.4 vs 51.3 s;
  28/85 accepted vs 11/125).
- `EUR_K3_s1`: **0.91x** (97 vs 106 passes, 21/21 accepted vs 20/23).
- `HGDP_K10_s1`: **0.94x** (163 vs 173 passes, 24/33 accepted vs 23/37).
- `AADR_1k_100k_K5`: **0.96x** (132 vs 137 passes, +0.23 LL).
- `AADR_1k_100k_K8`: **0.79x** (491 vs 620 passes, different local mode −136 LL).
- `HGDP_K5_s1`, `HGDP_K5/K10_svd`, `GL_d2_K3_obs`: **1.00x**, bit-identical
  (zero rejections in `dev`).

## How to test / benchmark

```bash
git worktree add ../tidygenclust_qn_retry 17b66f5
git -C ../tidygenclust_qn_retry apply ~/git/tidygenclust/dev_notes/radmix_qn_retry/qn3_ret1.patch
```

Install into its own `-O2` library and run balanced P-core repeats (`A B B A A B`)
against `dev`, focusing on genotype likelihoods (`gl_tibble` at depths 0.5x, 1x,
2x, 4x; `gl_curvature = "complete"` and `"observed"`; K = 2–8; multiple seeds,
checking both speed and final log-likelihood / mode quality).
