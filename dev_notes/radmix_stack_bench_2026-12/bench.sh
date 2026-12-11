#!/bin/bash
# The timed fits of one phase of the benchmark of the stacked admixer
# branches (A = dev 0.3.0, B = radmix_evaladmix 0.3.0.9004, C =
# radmix_qn_damp 0.3.0.9001) on manica01: see README.md in this folder.
#
# Usage: bench.sh <phase>   (phases: smoke hgdp8 gl8 aadr_sub aadr_full
#                            article eur hgdp1 topo)
# Environment: W (work folder, with libs/, data/, scripts/), OUT (CSV of
#   results), PAUSE (seconds between fits, 3).
#
# Each fit is one process (scripts/fit_one.R), pinned: 8P = P-cores 0-7 with
# 8 threads (OMP_PROC_BIND=close, OMP_PLACES=cores), 1P = core 2, 8E =
# E-cores 8-15 with 8 threads, all24 = cores 0-23 with 24 threads. Within a
# case the builds alternate (A B C for the first seed, C B A for the next,
# ...), and the first seed is run a second time (rep 2) in the opposite
# order, which gives the run-to-run noise. A fit whose RDS output exists is
# skipped, so that a phase resumes where it stopped.
set -uo pipefail
W=${W:-$HOME/project_temp/claude/tidygenclust/bench_stack}
D=$W/data
OUT=${OUT:-$W/results/fits.csv}
QDIR=$(dirname "$OUT")/q
PAUSE=${PAUSE:-3}
mkdir -p "$QDIR" "$W/logs"

cpus_for() {
  case $1 in
    8P) echo "0-7 8" ;;
    1P) echo "2 1" ;;
    8E) echo "8-15 8" ;;
    all24) echo "0-23 24" ;;
    *) echo "unknown cores $1" >&2; exit 1 ;;
  esac
}

# one <case> <build> <data file> <k> <seed> <cores> <rep> [key=value ...]
one() {
  local case=$1 build=$2 data=$3 k=$4 seed=$5 cl=$6 rep=$7
  shift 7
  [ -e "$QDIR/${case}_${build}_s${seed}_r${rep}.rds" ] && return 0
  local cpus threads
  read -r cpus threads <<< "$(cpus_for "$cl")"
  env OMP_NUM_THREADS="$threads" OMP_PROC_BIND=close OMP_PLACES=cores \
    OPENBLAS_NUM_THREADS=1 TMPDIR="$W/rtmp" \
    taskset -c "$cpus" Rscript "$W/scripts/fit_one.R" \
    lib="$W/libs/$build" build="$build" deps="$W/libs/deps" \
    data="$D/$data" case="$case" k="$k" seed="$seed" threads="$threads" \
    cpus="$cl" rep="$rep" out="$OUT" qdir="$QDIR" "$@" \
    >> "$W/logs/fits.log" 2>&1 ||
    echo "FAILED $case $build seed $seed rep $rep" >> "$W/logs/fits.log"
  sleep "$PAUSE"
}

# case_runs <case> <data file> <k> <cores> "<builds>" "<seeds>" <repeat 0|1>
#   [key=value ...]
case_runs() {
  local case=$1 data=$2 k=$3 cl=$4 rep1=$7
  local -a builds seeds rev order
  read -r -a builds <<< "$5"
  read -r -a seeds <<< "$6"
  shift 7
  local i n=0 s b
  for ((i = ${#builds[@]} - 1; i >= 0; i--)); do rev+=("${builds[$i]}"); done
  # read the data once, so that the first fit does not pay for the disk
  cat "$D/${data%.*}".* > /dev/null
  echo "$(date '+%F %T') case $case (load $(cut -d' ' -f1-3 /proc/loadavg))" \
    >> "$W/logs/fits.log"
  for s in "${seeds[@]}"; do
    if ((n % 2 == 0)); then order=("${builds[@]}"); else order=("${rev[@]}"); fi
    for b in "${order[@]}"; do one "$case" "$b" "$data" "$k" "$s" "$cl" 1 "$@"; done
    n=$((n + 1))
  done
  if [ "$rep1" = 1 ]; then
    if ((n % 2 == 0)); then order=("${builds[@]}"); else order=("${rev[@]}"); fi
    for b in "${order[@]}"; do
      one "$case" "$b" "$data" "$k" "${seeds[0]}" "$cl" 2 "$@"
    done
  fi
}

S5="1 2 3 4 5"
case $1 in
  smoke)  # untimed checks of the scripts, and of B = C where expected
    case_runs smoke_hgdp_k5 hgdp.gt 5 8P "A B C" "1" 0
    case_runs smoke_hgdp_k8 hgdp.gt 8 8P "A B C" "1" 0
    case_runs smoke_gl_d2_obs gl_d2.gl 5 8P "A B C" "1" 0 curv=observed
    case_runs smoke_aadr_sub_k5 aadr_sub.gt 5 8P "A B" "1" 0
    case_runs smoke_eur_k3_cv eur.gt 3 8P "A B" "1" 0 cv=1
    case_runs smoke_eur_k3_svd eur.gt 3 8P "A B" "1" 0 init=svd_block
    ;;
  hgdp8)
    for k in 3 5; do case_runs "hgdp_k${k}_8P" hgdp.gt $k 8P "A B" "$S5" 1; done
    for k in 8 10 15 20; do
      case_runs "hgdp_k${k}_8P" hgdp.gt $k 8P "A B C" "$S5" 1
    done
    ;;
  gl8)
    for d in d0.5 d1 d2 d4 dmix; do
      for curv in complete observed; do
        case_runs "gl_${d}_${curv}_k5_8P" "gl_$d.gl" 5 8P "A B" "1 2 3" 1 \
          curv=$curv
      done
    done
    ;;
  aadr_sub)
    case_runs aadr_sub_k5_8P aadr_sub.gt 5 8P "A B" "$S5" 1
    case_runs aadr_sub_k8_8P aadr_sub.gt 8 8P "A B C" "$S5" 1
    ;;
  aadr_full)
    case_runs aadr_full_k8_8P aadr_full.gt 8 8P "A B C" "1 2 3" 0
    ;;
  article)
    case_runs hgdp_k5_cv_8P hgdp.gt 5 8P "A B" "1" 1 cv=1
    case_runs hgdp_k10_cv_8P hgdp.gt 10 8P "A B C" "1" 1 cv=1
    case_runs hgdp_k5_svd_8P hgdp.gt 5 8P "A B" "1" 1 init=svd_block
    case_runs hgdp_k10_svd_8P hgdp.gt 10 8P "A B C" "1" 1 init=svd_block
    ;;
  eur)
    for k in 3 4; do case_runs "eur_k${k}_1P" eur.gt $k 1P "A B" "1 2 3" 1; done
    for k in 12 16; do
      case_runs "eur_k${k}_8P" eur.gt $k 8P "A B C" "1 2 3" 1
    done
    ;;
  hgdp1)
    case_runs hgdp_k5_1P hgdp.gt 5 1P "A B" "1" 1
    case_runs hgdp_k10_1P hgdp.gt 10 1P "A B C" "1" 1
    ;;
  topo)
    for cl in 8E all24; do
      for k in 10 20; do
        case_runs "hgdp_k${k}_${cl}" hgdp.gt $k "$cl" "A B C" "1" 1
      done
    done
    ;;
  *) echo "unknown phase $1" >&2; exit 1 ;;
esac
