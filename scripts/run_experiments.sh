#!/bin/bash
# The main experiments of the paper. Resumable: a finished log is skipped. Run it inside tmux or with nohup.
#
#   scripts/run_experiments.sh [STAGES]      default: ABCDEFGHI, always in this order
#
#   A  ordering time of planarcutter on all graphs, A_RUNS runs (default 5, runs in the outer loop); run 1 writes the
#      orders
#   B  quality of the planarcutter orders and of every baseline order that exists (IFC, IF-CCH, FlowCutter-3, METIS,
#      KaHIP-fast): CCH arcs, search space, elimination-tree height, customization time, 10^6 random queries
#   C  ablations: plain (no tunneling, no refinement, inertial-flow fallback) and lift (tunneling, no refinement)
#   D  no chain / tree contraction
#   E  refinement band: one width of 20 / 40 / 60 hops for every refined piece
#   F  per-stage profile
#   G  memory of building the CCH for the IFC and planarcutter orders
#   H  root separators of IFC and planarcutter (CSV in ROOTSEP_DIR, default results/rootsep; figure in FIG_DIR, default
#      results/fig)
#   I  thread scaling of planarcutter: all graphs at SCALE_THREADS threads (the default thread count is stage A)
#
# Threads, cpu pinning and the idle check before every run: see env.sh. The graphs ($GRAPHS) must be in $GRAPH_DIR
# (scripts/get_graphs.sh). A run that fails is reported at once; the script goes on and exits with status 1.
set -u
source "$(dirname "$0")/env.sh"
STAGES=${1:-ABCDEFGHI}
L=$LOG_DIR
SCALE_THREADS=${SCALE_THREADS:-$(default_scale_threads)}                # paper: 224 56 28 16 8 4 2 1
ROOTSEP_GRAPHS=${ROOTSEP_GRAPHS:-$(among "USA europe north-america europe-osm")}
FIG_GRAPHS=${FIG_GRAPHS:-$(among "USA europe-osm")}
ROOTSEP_DIR=${ROOTSEP_DIR:-$ROOT/results/rootsep}
FIG_DIR=${FIG_DIR:-$ROOT/results/fig}

has() {
  [[ $STAGES == *$1* ]]
}

check_setup $GRAPHS
commit=$(git -C $ROOT rev-parse --short HEAD 2>/dev/null || echo no-git)
echo "=== PlanarCutter experiments $(date) | stages $STAGES | $commit | logs $L"

if has A; then
  echo "=== (A) ordering time $(date)"
  for R in $(seq 1 ${A_RUNS:-5}); do
    mkdir -p $L/time/r$R
    for G in $GRAPHS; do
      F=$L/time/r$R/$G.log
      if [ $R = 1 ]; then
        planarcutter $F $G -o $ORDER_DIR/$G.main.order
      else
        planarcutter $F $G
      fi
      say "A r$R $G | ordering $(nd_time $F) s | $(hash_check $F $L/time/r1/$G.log)"
    done
  done
fi

if has B; then
  echo "=== (B) quality $(date)"
  mkdir -p $L/eval
  for G in $GRAPHS; do
    # structure (deterministic), one process: IFC (if present) and main
    orders="$ORDER_DIR/$G.main.order main"
    [ -s $(ifc_order $G) ] && orders="$(ifc_order $G) ifc $orders"
    evaluate $L/eval/$G.log $G -ss-only $orders
    # timing, one process per order
    for M in ifc if fc3 metis kahipf main; do
      O=$ORDER_DIR/$G.main.order
      [ $M = main ] || O=$(base_order $G $M)
      [ -s $O ] || continue
      eval_timing $G $O $M
    done
    say "B $G | $(grep -h '^\[eval\] .* query' $L/eval/$G.seq.*.log | sed 's/(1000000 queries.*//' | tr '\n' ' ')"
  done
fi

if has C; then
  echo "=== (C) ablations $(date)"
  mkdir -p $L/ablation
  for G in $GRAPHS; do
    planarcutter $L/ablation/$G.plain.log $G -tunnel 0 -refine 0 -if-fallback 1 -o $ORDER_DIR/$G.plain.order
    planarcutter $L/ablation/$G.lift.log $G -refine 0 -o $ORDER_DIR/$G.lift.order
    evaluate $L/ablation/$G.eval.log $G -ss-only $ORDER_DIR/$G.plain.order plain $ORDER_DIR/$G.lift.order lift
    say "C $G | plain $(nd_time $L/ablation/$G.plain.log) s, lift $(nd_time $L/ablation/$G.lift.log) s"
  done
fi

if has D; then
  echo "=== (D) no contraction $(date)"
  mkdir -p $L/nocontract
  for G in $GRAPHS; do
    planarcutter $L/nocontract/$G.log $G -contract 0 -o $ORDER_DIR/$G.nocontract.order
    evaluate $L/nocontract/$G.eval.log $G -ss-only $ORDER_DIR/$G.nocontract.order nocontract
    say "D $G | ordering $(nd_time $L/nocontract/$G.log) s"
  done
fi

if has E; then
  echo "=== (E) refinement band $(date)"
  mkdir -p $L/band
  for G in $GRAPHS; do
    for X in 20 40 60; do
      planarcutter $L/band/$G.u$X.log $G -band-small $X -band-big $X -o $ORDER_DIR/$G.u$X.order
    done
    evaluate $L/band/$G.eval.log $G -ss-only \
      $ORDER_DIR/$G.u20.order u20 $ORDER_DIR/$G.u40.order u40 $ORDER_DIR/$G.u60.order u60
    say "E $G | u20 $(nd_time $L/band/$G.u20.log) s, u40 $(nd_time $L/band/$G.u40.log) s, u60 $(nd_time $L/band/$G.u60.log) s"
  done
fi

if has F; then
  echo "=== (F) profile $(date)"
  mkdir -p $L/profile
  for G in $GRAPHS; do
    F=$L/profile/$G.log
    planarcutter $F $G -profile
    say "F $G | ordering $(nd_time $F) s | $(hash_check $F $L/time/r1/$G.log)"
  done
fi

if has G; then
  echo "=== (G) CCH build memory $(date)"
  mkdir -p $L/cchmem
  for G in $GRAPHS; do
    F=$L/cchmem/$G.log
    if ! grep -q "main.order |" $F 2>/dev/null; then
      orders=$ORDER_DIR/$G.main.order
      [ -s $(ifc_order $G) ] && orders="$(ifc_order $G) $orders"
      prep
      PARLAY_NUM_THREADS=$THREADS numactl --localalloc --physcpubind=$(cpus $THREADS) \
        $BIN/cch_mem $(graph $G).bin $orders > $F 2>&1
      report $F $?
    fi
    say "G $G | $(grep -c 'peak during build' $F) orders"
  done
fi

if has H; then
  echo "=== (H) root separators $(date)"
  mkdir -p $ROOTSEP_DIR $FIG_DIR
  for G in $ROOTSEP_GRAPHS; do
    C=$ROOTSEP_DIR/$G.csv
    if [ ! -s $C ]; then
      if [ -s $(ifc_order $G) ]; then
        $BIN/root_sep $(graph $G).bin $(ifc_order $G) IFC $C
        report $C $?
      fi
      $BIN/root_sep $(graph $G).bin $ORDER_DIR/$G.main.order main $C
      report $C $?
    fi
    say "H $G | $(cut -d, -f1 $C | sort | uniq -c | tr '\n' ' ')"
  done
  for G in $FIG_GRAPHS; do
    P=$FIG_DIR/root_seps_$G
    if [ ! -s $P.pdf ]; then
      # the separators of the methods in the CSV: IFC (if its order exists) and main
      methods=()
      grep -q '^IFC,' $ROOTSEP_DIR/$G.csv 2>/dev/null && methods+=("IFC:IFC")
      methods+=("main:PlanarCutter")
      python3 $ROOT/tools/plot_graph_seps.py $(graph $G).bin $ROOTSEP_DIR/$G.csv $P "${methods[@]}" \
        > $L/plot_$G.log 2>&1
      report $L/plot_$G.log $?
    fi
    say "H fig $G | $(ls $P.pdf 2>/dev/null)"
  done
fi

if has I; then
  echo "=== (I) thread scaling, all graphs x {$SCALE_THREADS} $(date)"
  mkdir -p $L/scaling
  for T in $SCALE_THREADS; do
    for G in $GRAPHS; do
      F=$L/scaling/$G.t$T.log
      planarcutter $F $G -t $T
      say "I $G t=$T | ordering $(nd_time $F) s | $(hash_check $F $L/time/r1/$G.log)"
    done
  done
fi

finish
