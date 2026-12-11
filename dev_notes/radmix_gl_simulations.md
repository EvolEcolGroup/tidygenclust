# Hard genotype-likelihood simulations for benchmarking `gt_radmix()`

Recorded 2026-12-08. Describes the simulated `tidypopgl::gl_tibble` benchmark
suite used on `manica01` (7 Dec 2026) to evaluate `gt_radmix()`'s damped
quasi-Newton retries (`radmix_qn_damp`, `0.3.0.9001`), zero-clamped observed
curvature (`GL_CURV_FLOOR = 0.0`), and EM priming (`n_em_iter = 0` vs `5`).

## Why this suite is harder than earlier GL benchmarks

Earlier genotype-likelihood benchmarks (`data-raw/radmix/gl/REPORT.md`,
November 2026: `200 × 50,000`, uniform `4×`, true `K = 3` fitted at `K = 3`)
and the overnight stack benchmark (`dev_notes/radmix_stack_bench_2026-12.md`,
7–8 December 2026: `1,000 × 100,000`, Balding–Nichols `Fst = 0.1`, true
`K = 5` fitted at `K = 5`) both fitted **at the true `K = K_true`**. Under
well-specified `K = K_true`, `gt_radmix()` converges in 13–25 iterations with
few quasi-Newton rejections (0–9 per fit in `radmix_stack_bench_2026-12.md`;
0–4 per fit at `K = 3` in this suite), so damped retries are barely triggered
and both suites show neutral (~0.95–1.06×) timing there.

In real exploratory analyses, however, users routinely sweep `K` past the true
number of ancestral populations (e.g. `K = 2..8` to choose `K` via CV or
`gt_evaladmix()`), and sequencing cohorts include low-coverage (`0.5×–2×`) or
strongly heterogeneous per-individual depths. When **`K > K_true`** on
uncertain genotype likelihoods (here `K = 5` fitted to true `K = 3`, analogous
to `EUR K = 12, 16` in `radmix_stack_bench_2026-12.md`), redundant clusters
create flat ridges and ill-conditioned Newton steps: in `0.3.0`, undamped ZAL
quasi-Newton extrapolation rejected **82% of iterations** (`1,658 / 2,015`)
under `gl_curvature = "complete"` and **76%** (`918 / 1,214`) under
`gl_curvature = "observed"`. This suite reproduces that hard overspecified GL
regime directly through the on-disk `tidypopgl::gl_tibble` source, resolving
the open question in `dev_notes/radmix_stack_bench_2026-12.md` about why the
7 Dec GL simulations saw 0.49–0.56× while the well-specified `K = 5` GL runs
saw ~1.01×.

## Simulation design

All five datasets share one underlying simulated diploid genotype matrix from
`radmix_simulate_admixed()` (`tests/testthat/helper-radmix-data.R`):

- **Dimensions:** `n = 400` individuals, `m = 50,000` loci, true `K = 3`.
- **Allele frequencies `P` (`3 × 50,000`):** independent `Beta(0.5, 0.5)` draws
  (U-shaped, many near 0 or 1 as in real SNP panels).
- **Ancestry proportions `Q` (`400 × 3`):** rows drawn from
  `Dirichlet(0.3, 0.3, 0.3)` (normalised `Gamma(0.3, 1)`), so most individuals
  have a dominant ancestry component with realistic admixture.
- **Genotypes `G`:** `Binomial(2, (QP)_ij)`, with `1%` set to `NA` at random.
- **Genotype simulation seed:** `20261207L`.

From `G`, five read-level genotype-likelihood datasets were generated with a
sequencing error rate of `err = 0.01` (`p_alt = c(err, 0.5, 1 - err)` for
genotypes `0, 1, 2`; zero reads where `G` is `NA` or Poisson draw is `0`,
producing equal likelihoods `1/3, 1/3, 1/3`):

| dataset | depth model | RNG seed | notes |
|---|---|---|---|
| `gl_d0.5` | `Poisson(0.5)` per cell (`radmix_simulate_gl(G, depth = 0.5)`) | `20261257L` | ultra-low coverage (~61% zero-read cells) |
| `gl_d1` | `Poisson(1.0)` per cell (`radmix_simulate_gl(G, depth = 1)`) | `20261307L` | low coverage (~37% zero-read cells) |
| `gl_d2` | `Poisson(2.0)` per cell (`radmix_simulate_gl(G, depth = 2)`) | `20261407L` | moderate-low coverage (~14% zero-read cells) |
| `gl_d4` | `Poisson(4.0)` per cell (`radmix_simulate_gl(G, depth = 4)`) | `20261607L` | moderate coverage (~2.8% zero-read cells) |
| `gl_mixed` | per-individual `d_i ~ Uniform(0.5, 6.0)`, then `Poisson(d_i)` | `20261299L` | heterogeneous cohort (hardest `0.3.0` case: 410 rej in `complete`, 307 in `observed`) |

Each log-likelihood array (`400 × 50,000 × 3`) was exponentiated, normalised
to sum to 1 per individual–locus cell, written in 5,000-locus chunks to a
gzipped Beagle file (`%.8g`, matching `tidypopgl` and `NGSadmix`), and imported
with `tidypopgl::gl_tibble(beagle = ..., backingfile = ...)` +
`tidypopgl::gl_save()` so fits exercise the real `tidypopgl` FBM source.

## Reproducible R script

```r
library(tidypopgen)
library(tidygenclust)
library(tidypopgl)

source("tests/testthat/helper-radmix-data.R")

write_beagle_and_gl <- function(ll_log, prefix) {
  beagle_file <- paste0(prefix, ".beagle.gz")
  n_indiv <- dim(ll_log)[1]
  n_loci <- dim(ll_log)[2]
  fai_file <- sub("\\.beagle\\.gz$", ".fai", beagle_file)
  writeLines(paste("1", n_loci * 100L + 1000L, 0L, 60L, 61L, sep = "\t"), fai_file)
  con <- gzfile(beagle_file, "wb")
  writeLines(paste(
    c("marker", "allele1", "allele2",
      rep(paste0("ind", seq_len(n_indiv)), each = 3L)),
    collapse = "\t"
  ), con)
  for (j0 in seq(1L, n_loci, by = 5000L)) {
    js <- j0:min(n_loci, j0 + 4999L)
    lk <- exp(ll_log[, js, , drop = FALSE])
    total <- lk[, , 1L] + lk[, , 2L] + lk[, , 3L]
    lik <- lk / as.vector(total)
    values <- matrix(
      sprintf("%.8g", aperm(lik, c(3L, 1L, 2L))),
      nrow = length(js),
      byrow = TRUE
    )
    writeLines(paste(
      sprintf("1_%d", as.integer(js * 100L)), 0L, 3L,
      apply(values, 1L, paste, collapse = "\t"),
      sep = "\t"
    ), con)
  }
  close(con)
  gl <- tidypopgl::gl_tibble(beagle = beagle_file, backingfile = prefix, quiet = TRUE)
  tidypopgl::gl_save(gl, file_name = paste0(prefix, ".gt"), quiet = TRUE)
  unlink(c(beagle_file, fai_file))
}

out_dir <- "~/project_temp/claude/tidygenclust/gl_bench/data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sim <- radmix_simulate_admixed(
  n = 400L, m = 50000L, k = 3L, missing = 0.01, seed = 20261207L
)
for (d in c(0.5, 1, 2, 4)) {
  set.seed(20261207L + as.integer(d * 100))
  ll <- radmix_simulate_gl(sim$genotypes, depth = d, err = 0.01)
  write_beagle_and_gl(ll, file.path(out_dir, sprintf("gl_d%g", d)))
}

# Mixed depth: per-individual mean depth ~ Uniform(0.5, 6.0)
set.seed(20261299L)
depths <- runif(400L, 0.5, 6.0)
G <- sim$genotypes
ll_mix <- array(0, dim = c(nrow(G), ncol(G), 3L))
eps <- 0.01
p_alt <- c(eps, 0.5, 1 - eps)
for (i in seq_len(nrow(G))) {
  g_row <- G[i, ]
  miss <- is.na(g_row)
  g_safe <- ifelse(miss, 0L, g_row)
  dp <- rpois(ncol(G), depths[i])
  dp[miss] <- 0L
  alt <- rbinom(ncol(G), dp, p_alt[g_safe + 1L])
  ref <- dp - alt
  l0 <- alt * log(eps) + ref * log(1 - eps)
  l1 <- (alt + ref) * log(0.5)
  l2 <- alt * log(1 - eps) + ref * log(eps)
  mx <- pmax(l0, l1, l2)
  zero <- dp == 0L
  l0 <- ifelse(zero, 0, l0 - mx)
  l1 <- ifelse(zero, 0, l1 - mx)
  l2 <- ifelse(zero, 0, l2 - mx)
  ll_mix[i, , 1L] <- l0
  ll_mix[i, , 2L] <- l1
  ll_mix[i, , 3L] <- l2
}
write_beagle_and_gl(ll_mix, file.path(out_dir, "gl_mixed"))
```

## Benchmark protocol and results (`manica01`, 2026-12-07)

Each build was installed into its own `-O2` library (`tidygenclust 0.3.0`
baseline `base` vs `mid1`, `mid2`, `scale2`, and `scale2_gl0`) alongside
`tidypopgen 1.1.0.9025` and `tidypopgl 0.2.0.9014`, and run in isolated R
processes pinned to 8 P-cores (`taskset -c 0-7`, `n_cores = 8`, default
`rtol = 1e-8`, `n_em_iter = 5`):

- **Sweep (`S2_gl_sweep`):** all 5 datasets × 2 random seeds (`seed = 1, 2`,
  10 fits per cell) at well-specified `K = 3` and overspecified `K = 5`, for
  both `gl_curvature = "complete"` and `"observed"`.
- **Balanced repeats (`S2_gl_timed`):** 3 alternated repeats on `gl_d1`,
  `gl_d2`, and `gl_mixed`.
- **EM priming check (`S2_gl_em0`):** `n_em_iter = 0` vs `5` on `gl_d1`,
  `gl_d2`, and `gl_mixed` (2 seeds each).

### Summary across all 5 datasets × 2 seeds (`8P`, `n_em_iter = 5`)

| K | `gl_curvature` | variant | total wall | ratio vs `base` | iters | QN rej | mean ΔLL vs `base` |
|---|---|---|---:|---:|---:|---:|---:|
| 3 | `complete` | `base` | 6.38 s | 1.000× | 171 | 24 | 0.00 |
| 3 | `complete` | `scale2` | 6.74 s | 1.057× | 176 | 7 | −0.04 |
| 3 | `observed` | `base` | 4.80 s | 1.000× | 122 | 6 | 0.00 |
| 3 | `observed` | `scale2_gl0` | **4.56 s** | **0.952×** | 108 | 3 | +0.04 |
| 5 | `complete` | `base` | 108.56 s | 1.000× | 2,015 | 1,658 | 0.00 |
| 5 | `complete` | `mid1` | 75.73 s | 0.698× | 1,303 | 669 | +46.1 |
| 5 | `complete` | `mid2` | 61.80 s | 0.569× | 1,030 | 337 | +3.0 |
| 5 | `complete` | `scale2` | **61.07 s** | **0.563×** | 1,054 | **237** | **+195.3** |
| 5 | `observed` | `base` | 67.04 s | 1.000× | 1,214 | 918 | 0.00 |
| 5 | `observed` | `mid1` | 50.77 s | 0.757× | 847 | 433 | −58.8 |
| 5 | `observed` | `mid2` | 50.71 s | 0.756× | 815 | 284 | −42.6 |
| 5 | `observed` | `scale2` | 48.81 s | 0.728× | 770 | 205 | −19.7 |
| 5 | `observed` | `scale2_gl0` | **33.14 s** | **0.494×** | **558** | **83** | **+41.0** |

### Per-depth breakdown at overspecified `K = 5` (sum over seeds 1 and 2, `8P`)

| dataset | `complete`: `base` → `scale2` | `observed`: `base` → `scale2_gl0` |
|---|---|---|
| `gl_d0.5` | 22.18 → 12.73 s (**0.57×**), 307 → 40 rej, +737.9 dLL | 7.49 → 5.67 s (**0.76×**), 80 → 14 rej, +1020.7 dLL |
| `gl_d1` | 20.59 → 7.49 s (**0.36×**), 336 → 11 rej, +103.4 dLL | 11.53 → 5.90 s (**0.51×**), 150 → 8 rej, −54.9 dLL |
| `gl_d2` | 20.34 → 13.38 s (**0.66×**), 285 → 50 rej, +242.5 dLL | 9.51 → 7.55 s (**0.79×**), 117 → 30 rej, +52.5 dLL |
| `gl_d4` | 19.56 → 13.33 s (**0.68×**), 320 → 86 rej, −66.7 dLL | 18.04 → 5.30 s (**0.29×**), 264 → 8 rej, −888.4 dLL |
| `gl_mixed` | 25.89 → 14.14 s (**0.55×**), 410 → 50 rej, −40.8 dLL | 20.46 → 8.71 s (**0.43×**), 307 → 23 rej, +74.9 dLL |

Key takeaways:

- **Why `K = 5` on true `K = 3` matters:** at well-specified `K = 3`, all
  variants finish in ~4.6–6.7 s for 10 fits with almost no rejections; at
  overspecified `K = 5`, `0.3.0` spends most of its time rejecting QN steps,
  and `scale2` + `GL_CURV_FLOOR = 0.0` cuts rejections by **86–91%** and wall
  time by **1.8×–2.0×** (**3.28×** comparing `observed` `scale2_gl0` against
  `0.3.0` `complete`).
- **`scale2` beats `mid1`/`mid2`:** scaling the extrapolation delta from `x1`
  (`scale = 1.0, 0.5, 0.25`, matching `admixer`) requires no extra `P` buffer
  and achieved both the fewest rejections and higher mean log-likelihood than
  midpoint damping (`0.5 * (x_qn + x2)`).
- **`n_em_iter = 5` kept:** dropping EM priming to `0` gave `−80.9` mean dLL
  on `scale2` and only a ~9.6% timing gain on `scale2_gl0`, so `n_em_iter = 5`
  remains the default.
