# Scripts and results of the stack benchmark (December 2026)

The report, with the design, the numbers and how to reproduce them, is
`../radmix_stack_bench_2026-12.md`. On manica01 the work folder was
`~/project_temp/claude/tidygenclust/bench_stack/` (scripts in `scripts/`).

- `make_data_gt.R`: the called-genotype sets (`hgdp`, `eur`, `aadr_full`,
  `aadr_sub`).
- `make_data_gl.R`: one simulated likelihood set (`gl_tibble`):
  `Rscript make_data_gl.R <data dir> <name> <depth or a-b> <seed>`.
- `fit_one.R`: one timed `gt_radmix()` fit; appends a row to the results
  CSV and saves Q and the log as an RDS.
- `bench.sh`: the fits of one phase, pinned and alternated.
- `run_desktop.sh`: the unattended driver (idle wait, phases, deadline,
  log posted on claude_jobs#3).
- `summarise.R`: `summary.md` and `cases.csv` from the fits.
- `results/fits.csv`: one row per fit (309 fits); `results/cases.csv` and
  `results/summary.md`: per case and build; `results/status.md`: the log of
  the night's run. The RDS files of Q (13 MB) were not kept.
- `laptop_fm2/`: the quick comparison with fastmixture2 on laptopX1gen14
  (HGDP K = 10, 4 P-cores): `bench_k10.sh`, `summarise_k10.R`, and in
  `results/` the runs, the `gt_radmix()` rows, fastmixture2's logs and
  `all_runs.csv`; in `starts/`, the fits of both programs from the same
  starting values (`starts.py`, `fit_start.R`, `expt.sh`, `expt2.sh`).
