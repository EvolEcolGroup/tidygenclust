#!/bin/bash
# Runs validate_svd_scores.R on manica01 (8 P-cores), from a checkout of
# tidygenf (branch southern_arc_article or later) and libraries holding
# tidygenclust (svd_shrinkage), tidypopgen (dev, with the pseudohaploid LD
# pruning) and tidygenf. Paths from the environment, with the defaults of
# December 2026.
W=${W:-~/project_temp/claude/tidygenf}
TGF=${TGF:-~/git/tidygenf}
OUT=${OUT:-$W/validate_svd}
export AADR_DIR=${AADR_DIR:-$W/aadr}
export TMPDIR=$W/rtmp
mkdir -p $OUT $TMPDIR
# the backing files written by the chunks of the article
rm -f $AADR_DIR/aadr_v66_1240k.bk $AADR_DIR/aadr_v66_1240k.rds \
  $AADR_DIR/southern_arc_1240k.bk $AADR_DIR/southern_arc_1240k.rds
cd $TGF/vignettes/articles
R_LIBS=$W/lib_tgc_shr:$W/lib_tpg:$W/lib_dev:$W/lib \
  OMP_NUM_THREADS=8 OMP_PROC_BIND=close OMP_PLACES=cores \
  taskset -c 0-7 Rscript $W/validate_svd_scores.R \
  $TGF/dev_notes/benchmarks/run_chunks.R $OUT 8 > $OUT/run.log 2>&1
