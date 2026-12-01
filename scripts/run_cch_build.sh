#!/bin/bash
# CCH construction time: RoutingKit's sequential constructor against the parallel construction. Resumable.
#
#   CCH_METHODS       whose orders to build for (default all: main ifc if fc3 metis kahipf parmetis); the baseline
#                     orders that do not exist are skipped
#   CCH_SERIAL_REPS   runs of the sequential constructor (default 1), median
#   CCH_SCALING=1     also the thread scaling of the parallel construction on the main orders of
#                     CCH_SCALE_GRAPHS at CCH_SCALE_THREADS threads
#
# One process per measurement:
#   serial    on NUMA node 0
#   parallel  all cores, interleaved memory; one warm-up run, then 5 runs, median. Afterwards every member of the
#             CCH is compared with the sequential constructor's.
# Logs: results/logs/cchbuild/<graph>.{serial,par}.<method>.log, results/logs/cchbuild/scaling/<graph>.t<threads>.log
set -u
source "$(dirname "$0")/env.sh"
L=$LOG_DIR/cchbuild
CCH_METHODS=${CCH_METHODS:-"main ifc if fc3 metis kahipf parmetis"}
CCH_SCALE_GRAPHS=${CCH_SCALE_GRAPHS:-$(among "NY CAL W CTR USA europe")}
CCH_SCALE_THREADS=${CCH_SCALE_THREADS:-$(default_scale_threads)}   # paper: 1 2 4 8 16 28 56 224
mkdir -p $L/scaling
check_setup $GRAPHS

# buildp LOG GRAPH "NUMACTL OPTIONS" THREADS [cch_build args]: one process (skipped if LOG is complete)
buildp() {
  local F=$1 G=$2 N=$3 T=$4
  shift 4
  grep -q '^\[rusage\]' $F 2>/dev/null && return 0
  prep
  PARLAY_NUM_THREADS=$T /usr/bin/time -f "$RUSAGE" numactl $N $BIN/cch_build $(graph $G) "$@" > $F 2>&1
  report $F $?
}

echo "=== CCH construction $(date)"
for G in $GRAPHS; do
  for M in $CCH_METHODS; do
    O=$ORDER_DIR/$G.main.order
    [ $M = main ] || O=$(base_order $G $M)
    [ -s $O ] || continue
    buildp $L/$G.serial.$M.log $G "--cpunodebind=0 --localalloc" $CORES_PER_NODE \
      serial -reps ${CCH_SERIAL_REPS:-1} $O $M
    buildp $L/$G.par.$M.log $G "--interleave=all --physcpubind=$(cpus $THREADS)" $THREADS \
      parallel -reps 5 -threads $THREADS -check $O $M
  done
  times=$(grep -h '^\[build\] .* \(serial\|parallel\) [0-9]' $L/$G.serial.*.log $L/$G.par.*.log 2>/dev/null |
    tr -s ' ' | sed 's/ | CCH arcs.*//; s/^\[build\] *//; s/ (median of [^)]*)//' | tr '\n' ';')
  same=$(grep -h 'check against' $L/$G.par.*.log 2>/dev/null | grep -c 'all members identical')
  say "$G | $times | $same identical"
done

if [ "${CCH_SCALING:-0}" = 1 ]; then
  echo "=== CCH construction scaling $(date)"
  for G in $CCH_SCALE_GRAPHS; do
    for T in $CCH_SCALE_THREADS; do
      F=$L/scaling/$G.t$T.log
      buildp $F $G "--interleave=all --physcpubind=$(cpus $T)" $T \
        parallel -reps 5 -threads $T $ORDER_DIR/$G.main.order main
      say "scaling $G t=$T | $(grep -h '^\[build\] .* parallel [0-9]' $F | sed 's/ | CCH arcs.*//; s/^\[build\] *//')"
    done
  done
fi
finish
