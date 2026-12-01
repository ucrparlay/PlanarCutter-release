#!/bin/bash
# Thread scaling of the parallel ordering algorithms: planarcutter and the InertialFlowCutter console's IF-CCH, IFC and
# FlowCutter-3, one run per graph, method and thread count. Resumable.
#
#   SCALE_GRAPHS    default: those of "germany asia north-america planet" that are in $GRAPHS
#   METHODS         default "main if ifc fc3", or "main" if IFC_CONSOLE is not set (main = planarcutter,
#                   planarcutter_seq at one thread; 4x2 = planarcutter -wide-dirs 4 -wide-fractions 0.25,0.33)
#   SCALE_THREADS   default as run_experiments.sh I (paper: "224 56 28 16 8 4 2 1"). The 112-thread times of the
#                   tables come from run_experiments.sh A (planarcutter) and from baselines.py; for the latter run this
#                   script with SCALE_THREADS=112, METHODS="if ifc fc3" and SCALE_GRAPHS set to all graphs.
#   IFC_CONSOLE     the InertialFlowCutter console binary (required for if, ifc, fc3; not bundled)
#   CACHETMPDIR     where the console caches the parsed graphs
#
# The console reads <graph>.dist.gr and <graph>.co from $GRAPH_DIR. Protocol as for planarcutter: cpus from cpus(),
# local memory, idle machine. Loading and preprocessing are not timed; the time is the console's own "running time" of
# the ordering command.
# Logs: results/logs/scaling/<graph>.t<threads>.log (main), results/logs/scaling/<graph>.4x2.t<threads>.log,
# results/logs/scaling_base/<graph>.<method>.t<threads>.log.
set -u
source "$(dirname "$0")/env.sh"
L=$LOG_DIR/scaling_base
SCALE_GRAPHS=${SCALE_GRAPHS:-$(among "germany asia north-america planet")}
if [ -z "${METHODS:-}" ]; then
  METHODS="main if ifc fc3"
  if [ -z "${IFC_CONSOLE:-}" ]; then
    echo "IFC_CONSOLE is not set: planarcutter only" \
      "(set it to the InertialFlowCutter console binary for if, ifc, fc3)" >&2
    METHODS=main
  fi
fi
case " $METHODS " in
  *" if "*|*" ifc "*|*" fc3 "*) : ${IFC_CONSOLE:?set IFC_CONSOLE to the InertialFlowCutter console binary} ;;
esac
SCALE_THREADS=${SCALE_THREADS:-$(default_scale_threads)}
check_setup $SCALE_GRAPHS
export CACHETMPDIR=${CACHETMPDIR:-${TMPDIR:-/tmp}/ifc_cache}
mkdir -p $L $LOG_DIR/scaling $CACHETMPDIR

# cmd_of METHOD THREADS: the console commands of one ordering
cmd_of() {
  case $1 in
    if)
      echo "flow_cutter_set thread_count $2 report_time reorder_nodes_in_inertial_flow_cch_order 0.2"
      ;;
    ifc)
      echo "flow_cutter_set geo_pos_ordering_cutter_count 8 flow_cutter_set thread_count $2" \
        "report_time reorder_nodes_in_accelerated_flow_cutter_cch_order"
      ;;
    fc3)
      echo "flow_cutter_set cutter_count 3 flow_cutter_set thread_count $2" \
        "report_time reorder_nodes_in_flow_cutter_cch_order"
      ;;
  esac
}

# rmcache PREFIX: remove the console's cache files of a graph. The cache of planet is larger than 4 GB, which the
# console cannot read back. The file name is the absolute input path reduced to its letters and digits.
rmcache() {
  local gr co
  gr=$(realpath -s $1.dist.gr | tr -cd '[:alnum:]')
  co=$(realpath -s $1.co | tr -cd '[:alnum:]')
  rm -f $CACHETMPDIR/flow_cutter_cached_dimacs_$gr $CACHETMPDIR/flow_cutter_cached_dimacs_coord_$co
}

# console LOG GRAPH METHOD THREADS: one run (skipped if LOG has a running time)
console() {
  local F=$1 G=$2 M=$3 T=$4 P
  P=$(graph $G)
  grep -q 'running time' $F 2>/dev/null && return 0
  [ $G = planet ] && rmcache $P
  prep
  /usr/bin/time -f "$RUSAGE" numactl --localalloc --physcpubind=$(cpus $T) timeout 86400 $IFC_CONSOLE \
    load_dimacs_graph $P.dist.gr load_dimacs_geo_pos $P.co \
    add_back_arcs remove_multi_arcs remove_loops \
    flow_cutter_set random_seed 5489 reorder_nodes_at_random reorder_nodes_in_preorder sort_arcs \
    $(cmd_of $M $T) \
    do_not_report_time save_permutation_of_nodes_since_last_file_load /dev/null > $F 2>&1
  report $F $?
  [ $G = planet ] && rmcache $P
  return 0
}

echo "=== ordering scaling: $METHODS $(date)"
for G in $SCALE_GRAPHS; do
  for M in $METHODS; do
    for T in $SCALE_THREADS; do
      case $M in
        main)
          F=$LOG_DIR/scaling/$G.t$T.log
          planarcutter $F $G -t $T
          t=$(nd_time $F)
          ;;
        4x2)
          F=$LOG_DIR/scaling/$G.4x2.t$T.log
          planarcutter $F $G -t $T -wide-dirs 4 -wide-fractions 0.25,0.33
          t=$(nd_time $F)
          ;;
        *)
          F=$L/$G.$M.t$T.log
          console $F $G $M $T
          t=$(grep -m1 -o 'running time : [0-9]*' $F | awk '{printf "%.3f", $NF/1e6}')
          ;;
      esac
      say "$G $M t=$T | ${t:-FAILED} s"
    done
  done
done
finish
