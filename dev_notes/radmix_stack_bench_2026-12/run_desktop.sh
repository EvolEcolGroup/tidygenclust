#!/bin/bash
# Unattended timed run on manica01 of the benchmark of the stacked admixer
# branches against dev (claude_jobs#3; README.md in this folder): the
# phases of bench.sh, in order of priority, once the machine is idle.
# Started with a transient systemd user unit:
#
#   systemd-run --user --unit=tgc-stack-bench \
#     bash ~/project_temp/claude/tidygenclust/bench_stack/scripts/run_desktop.sh
#
# - waits until the machine is idle (5-min load below IDLE_LOAD for three
#   checks in a row, 5 minutes apart), and before each phase waits for the
#   load left by the previous one to settle;
# - runs each phase once (a marker in $WORK/done lets a rerun continue, and
#   bench.sh skips the fits already done);
# - starts no phase after NO_START_AFTER (Andrea is back at the machine);
# - logs every step, with the load, to $WORK/status.md, and at the end posts
#   the log on the claude_jobs issue. The results stay on manica01
#   ($WORK/results); a session copies, summarises and commits them.
set -uo pipefail

# ---- CONFIG ------------------------------------------------------------------
JOB=tgc-stack-bench
WORK=${WORK:-$HOME/project_temp/claude/tidygenclust/bench_stack}
ISSUE=${ISSUE:-dramanica/claude_jobs/issues/3}
IDLE_LOAD=${IDLE_LOAD:-1.0}
NO_START_AFTER=${NO_START_AFTER:-2026-12-08 08:00}
PHASES=${PHASES:-hgdp8 gl8 aadr_sub aadr_full article hgdp1 eur topo}
unset OMP_NUM_THREADS OMP_THREAD_LIMIT
# ------------------------------------------------------------------------------

STATUS=$WORK/status.md; DONE=$WORK/done; LOGS=$WORK/logs
mkdir -p "$DONE" "$LOGS" "$WORK/results"
exec 9> "$WORK/lock"
flock -n 9 || { echo "already running"; exit 0; }

say() { echo "- $(date '+%a %d %b %H:%M'): $*" | tee -a "$STATUS"; }
load() { cut -d' ' -f1-3 /proc/loadavg; }
lt() { awk -v a="$1" -v b="$2" 'BEGIN { exit !(a < b) }'; }
too_late() { [ "$(date +%s)" -ge "$(date -d "$NO_START_AFTER" +%s)" ]; }

wait_idle() {  # three checks in a row, 5 minutes apart
  local ok=0
  while [ $ok -lt 3 ]; do
    too_late && return 1
    if lt "$(cut -d' ' -f2 /proc/loadavg)" "$IDLE_LOAD"; then ok=$((ok + 1)); else ok=0; fi
    [ $ok -lt 3 ] && sleep 300
  done
  return 0
}
settle() {  # the 1-min load below 1; after 30 min, wait for idle again
  local n=0
  while ! lt "$(cut -d' ' -f1 /proc/loadavg)" 1.0; do
    sleep 60; n=$((n + 1))
    if [ $n -ge 30 ]; then
      say "load still $(load) after 30 min: waiting for idle"
      wait_idle || return 1; n=0
    fi
  done
}
phase() {  # phase <name>: bench.sh <name>, once
  local name=$1
  [ -e "$DONE/$name" ] && return 0
  if too_late; then say "not started: $name (after $NO_START_AFTER)"; return 1; fi
  settle || { say "not started: $name (machine busy)"; return 1; }
  say "start $name (load $(load))"
  local t0=$SECONDS
  if bash "$WORK/scripts/bench.sh" "$name" >> "$LOGS/phase_$name.log" 2>&1; then
    touch "$DONE/$name"
    say "done $name ($(( (SECONDS - t0) / 60 )) min, $(grep -c FAILED "$LOGS/fits.log") failed fits so far)"
  else
    say "FAILED $name ($(( (SECONDS - t0) / 60 )) min), see logs/phase_$name.log"
  fi
}

report() {
  trap - EXIT
  local n_fits=0
  [ -f "$WORK/results/fits.csv" ] && n_fits=$(($(wc -l < "$WORK/results/fits.csv") - 1))
  say "reporting ($n_fits fits in results/fits.csv)"
  {
    echo "## $(date +%F): unattended run of $JOB finished (manica01)"
    echo
    echo "Benchmark of the stacked admixer branches (\`radmix_qn_damp\` → \`radmix_evaladmix\`, 0.3.0.9001–0.3.0.9004) against \`dev\` (0.3.0). Results on manica01 in \`$WORK/results\`; not summarised or committed yet."
    echo
    cat "$STATUS"
  } > "$WORK/comment.md"
  gh api "repos/$ISSUE/comments" -F body=@"$WORK/comment.md" >> "$LOGS/report.log" 2>&1 ||
    say "could not post the comment; it is in $WORK/comment.md"
}

trap report EXIT
say "run started; waiting for the machine to be idle (5-min load < $IDLE_LOAD)"
if ! wait_idle; then say "the machine was never idle before $NO_START_AFTER: nothing run"; exit 0; fi
say "machine idle (load $(load))"
for p in $PHASES; do phase "$p"; done
say "all phases run"
