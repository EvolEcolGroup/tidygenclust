#!/bin/bash
# Runs bench_gl.R in the order A B B A A B on the P-cores (8 threads),
# after waiting for the 1-minute load to fall below 1.
W=~/project_temp/claude/tidygenf
B=$W/bench_gl
OUT=$B/${OUT_NAME:-out}
rm -rf $OUT && mkdir -p $OUT
for i in $(seq 1 60); do
  l=$(cut -d" " -f1 /proc/loadavg)
  awk -v l="$l" 'BEGIN { exit !(l < 1) }' && break
  sleep 10
done
echo "start $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" > $OUT/run.log
k=0
for v in A B B A A B; do
  k=$((k + 1))
  if [ $v = A ]; then lib=$W/lib_tgc_base; else lib=$W/${LIB_B:-lib_tgc}; fi
  echo "run $k $v load $(cut -d' ' -f1-3 /proc/loadavg)" >> $OUT/run.log
  R_LIBS=$W/lib_tpg:$W/lib OMP_NUM_THREADS=8 OMP_PROC_BIND=close \
    OMP_PLACES=cores OPENBLAS_NUM_THREADS=1 taskset -c 0-7 \
    Rscript $B/bench_gl.R $v $lib $B/gl_2000x100000.rds $OUT 8 $k \
    >> $OUT/run.log 2>&1
  sleep 20
done
Rscript $B/compare_gl.R $OUT >> $OUT/run.log 2>&1
echo "end $(date)" >> $OUT/run.log
