#!/bin/bash
# Quick benchmark on laptopX1gen14 (8 Dec 2026): HGDP 1,043 x 130,943,
# K = 10, on the 4 P-cores (cores 0-3, 4 threads):
#   A = tidygenclust 0.3.0 (dev 391ec8a), B = 0.3.0.9004 (radmix_evaladmix
#   aaaf9da), F = fastmixture2 2.3.0 (PyPI wheel, in venv/).
# Random starts (seeds 1-5) and SVD starts (seeds 1-3); builds alternated
# (A B F, then F B A, ...), and seed 1 repeated in the opposite order.
# gt_radmix() runs through the stack benchmark's fit_one.R (times the
# gt_radmix() call only); every run is also timed whole with /usr/bin/time.
set -uo pipefail
W=$HOME/project_temp/claude/tidygenclust/bench_laptop
S=$HOME/project_temp/claude/tidygenclust/wt_evaladmix/dev_notes/radmix_stack_bench_2026-12
OUT=$W/results
PAUSE=${PAUSE:-5}
mkdir -p "$OUT/q" "$OUT/fm2" "$W/rtmp"
RUNS=$OUT/runs.csv
[ -f "$RUNS" ] || echo "build,init,seed,rep,wall_s,peak_mb,load_before,date" > "$RUNS"
pin=(env OMP_NUM_THREADS=4 OMP_PROC_BIND=close OMP_PLACES=cores
  OPENBLAS_NUM_THREADS=1 TMPDIR="$W/rtmp" taskset -c 0-3)

one() { # build init seed rep
  local b=$1 init=$2 seed=$3 rep=$4
  local tag=${b}_${init}_s${seed}_r${rep} dir load tlog
  load=$(cut -d' ' -f1 /proc/loadavg)
  if [ "$b" = F ]; then
    dir=$OUT/fm2
    local extra=()
    [ "$init" = random ] && extra=(--random-init)
    /usr/bin/time -v -o "$dir/$tag.time" "${pin[@]}" "$W/venv/bin/fastmixture2" \
      --bfile "$W/data/hgdp_bench" --K 10 --threads 4 --seed "$seed" \
      "${extra[@]}" --out "$dir/$tag" > "$dir/$tag.console" 2>&1
  else
    dir=$OUT/q
    /usr/bin/time -v -o "$dir/$tag.time" "${pin[@]}" Rscript "$S/fit_one.R" \
      lib="$W/libs/$b" build="$b" data="$W/data/hgdp.gt" \
      case="hgdp_k10_4P_$init" k=10 seed="$seed" threads=4 cpus=4P \
      init="$init" rep="$rep" out="$OUT/radmix.csv" qdir="$dir" \
      > "$dir/$tag.console" 2>&1
  fi
  tlog=$dir/$tag.time
  local wall peak
  wall=$(awk -F': ' '/Elapsed \(wall clock\)/ {n = split($2, a, ":");
    s = 0; for (i = 1; i <= n; i++) s = s * 60 + a[i]; print s}' "$tlog")
  peak=$(awk '/Maximum resident set size/ {printf "%.0f", $NF / 1024}' "$tlog")
  echo "$b,$init,$seed,$rep,$wall,$peak,$load,$(date '+%F %T')" >> "$RUNS"
  echo "$(date +%T) $tag: ${wall} s"
  sleep "$PAUSE"
}

order() { # seed index -> build order
  if [ $(($1 % 2)) -eq 1 ]; then echo "A B F"; else echo "F B A"; fi
}

for init in random svd; do
  if [ "$init" = random ]; then seeds="1 2 3 4 5"; else seeds="1 2 3"; fi
  for s in $seeds; do
    for b in $(order "$s"); do one "$b" "$init" "$s" 1; done
  done
  for b in $(order 2); do one "$b" "$init" 1 2; done
done
echo "DONE $(date +%T)"
