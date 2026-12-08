#!/bin/bash
# Same starts for gt_radmix() (B = 0.3.0.9004) and fastmixture2 2.3.0, HGDP
# K = 10, 4 P-cores (laptopX1gen14, 8 Dec 2026):
#   E1  fastmixture2's own random start (seeds 1-10), fitted by both
#       (gt_radmix() through init_q/init_p, hence without EM priming)
#   E2  gt_radmix()'s start after its 5 EM steps (seeds 1-5), fitted by
#       fastmixture2 through --resume (gt_radmix()'s fits from these points
#       are those of the benchmark, bench_k10.sh)
# The programs alternate (B F, then F B, ...).
set -uo pipefail
W=$HOME/project_temp/claude/tidygenclust/bench_laptop
S=$W/starts
OUT=$S/results
mkdir -p "$OUT"
pin=(env OMP_NUM_THREADS=4 OMP_PROC_BIND=close OMP_PLACES=cores
  OPENBLAS_NUM_THREADS=1 TMPDIR="$W/rtmp" taskset -c 0-3)
CSV=$OUT/runs.csv
[ -f "$CSV" ] || echo "expt,program,seed,wall_s" > "$CSV"

wall() {
  awk -F': ' '/Elapsed \(wall clock\)/ {n = split($2, a, ":"); s = 0;
    for (i = 1; i <= n; i++) s = s * 60 + a[i]; print s}' "$1"
}
rad() { # expt seed start
  local tag=$1_B_s$2
  /usr/bin/time -v -o "$OUT/$tag.time" "${pin[@]}" Rscript "$S/fit_start.R" \
    lib="$W/libs/B" data="$W/data/hgdp.gt" mode=fit start="$S/$3" \
    label="$1" out="$OUT/radmix.csv" rds="$OUT/$tag.rds" \
    > "$OUT/$tag.console" 2>&1
  echo "$1,B,$2,$(wall "$OUT/$tag.time")" >> "$CSV"
  echo "$(date +%T) $tag $(wall "$OUT/$tag.time") s"
  sleep 5
}
fm2() { # expt seed [resume file]
  local tag=$1_F_s$2 extra=(--random-init)
  [ $# -ge 3 ] && extra+=(--resume "$3")
  /usr/bin/time -v -o "$OUT/$tag.time" "${pin[@]}" "$W/venv/bin/fastmixture2" \
    --bfile "$W/data/hgdp_bench" --K 10 --threads 4 --seed "$2" \
    "${extra[@]}" --out "$OUT/$tag" > "$OUT/$tag.console" 2>&1
  echo "$1,F,$2,$(wall "$OUT/$tag.time")" >> "$CSV"
  echo "$(date +%T) $tag $(wall "$OUT/$tag.time") s"
  sleep 5
}

for s in 1 2 3 4 5 6 7 8 9 10; do
  if [ $((s % 2)) -eq 1 ]; then
    rad E1 "$s" "fm2_s$s"; fm2 E1 "$s"
  else
    fm2 E1 "$s"; rad E1 "$s" "fm2_s$s"
  fi
done
for s in 1 2 3 4 5; do
  fm2 E2 "$s" "$S/rad_s$s.npz"
done
echo "DONE $(date +%T)"
