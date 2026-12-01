#!/bin/bash
# Sequential nested-dissection baselines on all graphs: one run each on one core (cpu 0, local memory). Resumable.
#
#   metis    METIS ndmetis (METIS_NodeND, default options);     time: METIS's own "Ordering" time
#   kahipf   KaHIP fast_node_ordering (reductions + METIS ND);  time: KaHIP's "time spent to compute node ordering"
#
# Neither program is bundled. Set METIS and KAHIP to the two executables if they are not on PATH; a method whose
# program is missing is skipped.
# Input: the .bin graphs converted with build/bin2metis (unweighted, simple, vertex ids kept), so the orders can
# be evaluated directly (run_experiments.sh B). Reading and writing files is not timed.
# Logs: results/logs/ndbase/<graph>.<method>.log; orders: $ORDER_DIR/<graph>.<method>.order.
set -u
source "$(dirname "$0")/env.sh"
L=$LOG_DIR/ndbase
METIS_GRAPH_DIR=${METIS_GRAPH_DIR:-$ROOT/results/metis_graphs}   # converted graphs (also read by run_parmetis.sh)
METIS=${METIS:-ndmetis}
KAHIP=${KAHIP:-fast_node_ordering}
ONE="numactl --physcpubind=0 --localalloc"
mkdir -p $L $METIS_GRAPH_DIR

HAVE_METIS=1
HAVE_KAHIP=1
command -v $METIS > /dev/null || { HAVE_METIS=0; echo "$METIS not found (set METIS): METIS skipped" >&2; }
command -v $KAHIP > /dev/null || { HAVE_KAHIP=0; echo "$KAHIP not found (set KAHIP): KaHIP skipped" >&2; }
[ $HAVE_METIS = 1 ] || [ $HAVE_KAHIP = 1 ] || exit 1
check_setup $GRAPHS

echo "=== METIS / KaHIP-fast, one core $(date)"
for G in $GRAPHS; do
  MG=$METIS_GRAPH_DIR/$G.graph
  if [ ! -s $MG ]; then
    PARLAY_NUM_THREADS=$THREADS $BIN/bin2metis $(graph $G).bin $MG > $L/$G.conv.log 2>&1
    report $L/$G.conv.log $?
  fi

  F=$L/$G.metis.log
  if [ $HAVE_METIS = 1 ] && ! grep -q 'METIS time' $F 2>/dev/null; then
    prep
    /usr/bin/time -f "$RUSAGE" $ONE timeout 86400 $METIS $MG > $F 2>&1
    report $F $?
    # ndmetis writes <graph>.iperm: line v = rank of vertex v
    $BIN/ranks2order $MG.iperm $ORDER_DIR/$G.metis.order > /dev/null && rm -f $MG.iperm
  fi

  F=$L/$G.kahipf.log
  T=$ORDER_DIR/$G.kahipf.ord
  if [ $HAVE_KAHIP = 1 ] && ! grep -q 'time spent to compute node ordering' $F 2>/dev/null; then
    prep
    /usr/bin/time -f "$RUSAGE" $ONE timeout 86400 $KAHIP $MG --output_filename=$T > $F 2>&1
    report $F $?
    # KaHIP writes a header line, then "vertex<TAB>rank" (1-based)
    tail -n +2 $T | cut -f2 | awk '{print $1 - 1}' > $T.ranks &&
      $BIN/ranks2order $T.ranks $ORDER_DIR/$G.kahipf.order > /dev/null &&
      rm -f $T $T.ranks
  fi

  tm=$(grep -m1 -o 'Ordering: *[0-9.]*' $L/$G.metis.log | awk '{print $NF}')
  tk=$(grep -m1 -o 'time spent to compute node ordering [0-9.]*' $L/$G.kahipf.log | awk '{print $NF}')
  say "$G | metis $tm s | kahipf $tk s"
done
finish
