# Common settings and helpers of the experiment scripts (sourced, bash).
# Every variable below can be overridden from the environment.

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
BIN=$ROOT/build

# --- paths
GRAPH_DIR=${GRAPH_DIR:-$ROOT/data}                      # input graphs: <graph>.bin (or <graph>.dist.gr + <graph>.co)
ORDER_DIR=${ORDER_DIR:-$ROOT/results/orders}            # orders written by the scripts: <graph>.<name>.order
BASELINE_ORDER_DIR=${BASELINE_ORDER_DIR:-$ORDER_DIR}    # InertialFlowCutter orders: <graph>.{ifc,if,fc3}.order
LOG_DIR=${LOG_DIR:-$ROOT/results/logs}

# --- graphs of the paper: DIMACS9, DIMACS10, OpenStreetMap extracts
GRAPHS=${GRAPHS:-"NY FLA CAL E W CTR USA germany asia europe australia south-america africa north-america europe-osm planet"}

# --- machine topology, read from sysfs (and restricted to the cpus this process may use): the first hyperthread of
# every core, by NUMA node. cpus() below turns a thread count into a cpu list. On the machine of the paper, 4 NUMA
# nodes x 28 cores with two hyperthreads each, this gives CORES = 112 and CORES_PER_NODE = 28.
# expand_cpus LIST: "0-3,8" -> "0 1 2 3 8"
expand_cpus() {
  local part
  for part in ${1//,/ }; do
    case $part in
      *-*) seq ${part%-*} ${part#*-} ;;
      *) echo $part ;;
    esac
  done | tr '\n' ' '
}
read_topology() {
  local allowed online d node_cpus cpu first count=0
  allowed=" $(expand_cpus "$(awk '/^Cpus_allowed_list/ {print $2}' /proc/self/status)") "
  online=$(cat /sys/devices/system/cpu/online 2>/dev/null || echo 0-$(($(nproc --all) - 1)))
  NODE_CORES=()   # NODE_CORES[i]: the core cpus of the i-th NUMA node, ascending
  ALL_CPUS=""     # every usable cpu, hyperthreads included
  for d in $(ls -d /sys/devices/system/node/node[0-9]* 2>/dev/null | sort -V) ""; do
    if [ -n "$d" ]; then
      node_cpus=$(expand_cpus "$(cat $d/cpulist)")
    elif [ ${#NODE_CORES[@]} = 0 ]; then
      node_cpus=$(expand_cpus "$online")   # no NUMA information: one node
    else
      break
    fi
    local cores=""
    for cpu in $node_cpus; do
      [[ $allowed == *" $cpu "* ]] || continue
      ALL_CPUS="$ALL_CPUS $cpu"
      first=$(cut -d, -f1 /sys/devices/system/cpu/cpu$cpu/topology/thread_siblings_list 2>/dev/null)
      [ "${first%-*}" = "" ] || [ "${first%-*}" = $cpu ] && cores="$cores $cpu"
    done
    [ -n "$cores" ] && NODE_CORES+=("${cores# }")
  done
  ALL_CPUS=${ALL_CPUS# }
}
read_topology
NUMA_NODES=${#NODE_CORES[@]}
CORES=0
for _cores in "${NODE_CORES[@]}"; do CORES=$((CORES + $(wc -w <<< "$_cores"))); done
CORES_PER_NODE=$(wc -w <<< "${NODE_CORES[0]}")   # cores of the first NUMA node (sequential runs bind to it)
HYPERTHREADS=$(wc -w <<< "$ALL_CPUS")
THREADS=${THREADS:-$CORES}                        # default thread count: one per core (112 in the paper)
# thread counts of the scaling runs: all hyperthreads, CORES / 2, CORES / 4 and the powers of two from 16 down
# (in the paper: 224 56 28 16 8 4 2 1; CORES itself is the default thread count of stage A)
default_scale_threads() {
  local t list=""
  [ $HYPERTHREADS -gt $CORES ] && list=$HYPERTHREADS
  for t in $((CORES / 2)) $((CORES / 4)) 16 8 4 2 1; do
    [ $t -ge 1 ] && [ $t -lt $CORES ] && [[ " $list " != *" $t "* ]] && list="$list $t"
  done
  echo $list
}

# among LIST: the graphs of LIST that are also in $GRAPHS, or else the first graph of $GRAPHS
among() {
  local g out=""
  for g in $1; do
    [[ " $GRAPHS " == *" $g "* ]] && out="$out $g"
  done
  [ -n "$out" ] && echo $out || echo ${GRAPHS%% *}
}

# --- allocator: all runs preload jemalloc when it is installed
JEMALLOC=${JEMALLOC:-/usr/lib64/libjemalloc.so.2}
if [ -z "${LD_PRELOAD:-}" ] && [ -e "$JEMALLOC" ]; then
  export LD_PRELOAD=$JEMALLOC
fi

# --- before every timed run (prep)
PREP_IDLE=${PREP_IDLE:-2}                  # seconds the machine must be idle
PREP_MAX_RUNNABLE=${PREP_MAX_RUNNABLE:-8}  # idle = at most this many runnable processes
PREP_DROP_MIN=${PREP_DROP_MIN:-20}         # drop the page cache at most every this many minutes
# command that drops the page cache (needs root), e.g. "sudo sh -c 'sync; echo 3 > /proc/sys/vm/drop_caches'";
# empty: the cache is never dropped
DROP_CACHES_CMD=${DROP_CACHES_CMD:-}

# /usr/bin/time format of every measured process (make_tables.py parses it)
RUSAGE="[rusage] maxrss %M KB wall %e s"

mkdir -p "$ORDER_DIR" "$LOG_DIR"

say() {
  echo "$* | $(date +%T)"
}

# check_setup [GRAPH...]: exits with a message unless the tools and the graphs a script needs are there
check_setup() {
  local missing="" g
  for g in numactl timeout; do
    command -v $g > /dev/null || missing="$missing\n  the command $g"
  done
  /usr/bin/time -f '' true > /dev/null 2>&1 || missing="$missing\n  GNU time as /usr/bin/time"
  for g in planarcutter planarcutter_seq planarcutter_eval; do
    [ -x $BIN/$g ] || missing="$missing\n  $BIN/$g (run make)"
  done
  for g in "$@"; do
    [ -s $GRAPH_DIR/$g.bin ] || { [ -s $GRAPH_DIR/$g.dist.gr ] && [ -s $GRAPH_DIR/$g.co ]; } ||
      missing="$missing\n  the graph $GRAPH_DIR/$g.bin (scripts/get_graphs.sh $g)"
  done
  if [ $CORES -lt 1 ]; then
    missing="$missing\n  the cpu topology (redefine cpus() in env.sh)"
  fi
  if [ -n "$missing" ]; then
    echo -e "missing:$missing" >&2
    exit 1
  fi
}

# Failed runs are reported as they happen and counted; finish exits with status 1 if any run failed.
FAILED_RUNS=0
# report LOG STATUS: reports a run that exited with STATUS != 0, with the last line of its log
report() {
  [ $2 = 0 ] && return 0
  FAILED_RUNS=$((FAILED_RUNS + 1))
  echo "FAILED (exit status $2): $1: $(grep -v '^\[rusage\]\|^Command exited' $1 2>/dev/null | tail -n 1)" >&2
  return 0
}
finish() {
  echo "=== done $(date)"
  if [ $FAILED_RUNS -gt 0 ]; then
    echo "=== $FAILED_RUNS runs FAILED, see the messages above" >&2
    exit 1
  fi
}

# graph NAME: path prefix of a graph
graph() {
  echo $GRAPH_DIR/$1
}

# base_order GRAPH METHOD: order file of a baseline.
#   ifc, if, fc3     InertialFlowCutter console (not produced by these scripts), in $BASELINE_ORDER_DIR
#   metis, kahipf    run_nd_baselines.sh
#   parmetis         run_parmetis.sh
base_order() {
  case $2 in
    ifc|if|fc3) echo $BASELINE_ORDER_DIR/$1.$2.order ;;
    *) echo $ORDER_DIR/$1.$2.order ;;
  esac
}

ifc_order() {
  base_order $1 ifc
}

# cpus T: cpu list for T threads. One hyperthread per core, filling the first NUMA node first, then the second, ...;
# from $CORES threads all cores, from $HYPERTHREADS threads all hyperthreads.
cpus() {
  local t=$1 list=""
  if [ $t -ge $HYPERTHREADS ]; then
    list="$ALL_CPUS"
  else
    list=$(echo "${NODE_CORES[@]}" | tr ' ' '\n' | head -n $t | tr '\n' ' ')
  fi
  echo $list | tr ' ' ','
}

# wait_idle [SECONDS]: wait until the machine has been idle for that many consecutive seconds
wait_idle() {
  local need=${1:-10} ok=0 r
  while [ $ok -lt $need ]; do
    r=$(cut -d' ' -f4 /proc/loadavg | cut -d/ -f1)
    if [ $r -le $PREP_MAX_RUNNABLE ]; then
      ok=$((ok + 1))
    else
      ok=0
    fi
    sleep 1
  done
}

# prep [SECONDS]: called before every timed run. Drops the page cache if the last drop is old enough (this only
# keeps the cache from filling the NUMA nodes; reading the input is never timed), then waits for an idle machine.
prep() {
  local f=${TMPDIR:-/tmp}/pnd_last_drop now
  now=$(date +%s)
  if [ -n "$DROP_CACHES_CMD" ]; then
    if [ ! -s "$f" ] || [ $((now - $(cat "$f"))) -ge $((60 * PREP_DROP_MIN)) ]; then
      eval "$DROP_CACHES_CMD" > /dev/null 2>&1
      echo $now > "$f"
    fi
  fi
  wait_idle ${1:-$PREP_IDLE}
}

# planarcutter LOG GRAPH [-t THREADS] [planarcutter flags]: one ordering run; one thread uses the sequential build
# planarcutter_seq.
# Skipped if LOG already has an order hash.
planarcutter() {
  local L=$1 G=$2 T=$THREADS X=$BIN/planarcutter
  shift 2
  if [ "${1:-}" = "-t" ]; then
    T=$2
    shift 2
  fi
  [ $T = 1 ] && X=$BIN/planarcutter_seq
  grep -q '^\[order\] hash' $L 2>/dev/null && return 0
  prep
  PARLAY_NUM_THREADS=$T /usr/bin/time -f "$RUSAGE" numactl --localalloc --physcpubind=$(cpus $T) \
    timeout 86400 $X $(graph $G) "$@" > $L 2>&1
  report $L $?
}

# evaluate LOG GRAPH [planarcutter_eval flags] ORDER NAME ...: CCH quality of several orders in one process.
# Skipped if LOG is complete (the line of the last order and the [rusage] line of a finished process).
evaluate() {
  local L=$1 G=$2
  shift 2
  local last=${@: -1}
  grep -q "^\[eval\] $last " $L 2>/dev/null && grep -q '^\[rusage\]' $L && return 0
  prep
  PARLAY_NUM_THREADS=$THREADS /usr/bin/time -f "$RUSAGE" numactl --localalloc --physcpubind=$(cpus $THREADS) \
    $BIN/planarcutter_eval $(graph $G) "$@" > $L 2>&1
  report $L $?
}

# evalp LOG GRAPH "NUMACTL OPTIONS" THREADS [planarcutter_eval args] ORDER NAME: one timing process.
# Skipped if LOG is complete.
evalp() {
  local L=$1 G=$2 N=$3 T=$4
  shift 4
  grep -q '^\[rusage\]' $L 2>/dev/null && return 0
  prep
  PARLAY_NUM_THREADS=$T /usr/bin/time -f "$RUSAGE" numactl $N $BIN/planarcutter_eval $(graph $G) "$@" > $L 2>&1
  report $L $?
}

# eval_timing GRAPH ORDER NAME: customization and query times of one order, one process each:
#   $LOG_DIR/eval/GRAPH.seq.NAME.log   sequential customization and 10^6 random queries, on NUMA node 0
#   $LOG_DIR/eval/GRAPH.par.NAME.log   parallel customization on all cores, interleaved memory
# Customization times are medians of 5 runs.
eval_timing() {
  local G=$1 O=$2 M=$3
  evalp $LOG_DIR/eval/$G.seq.$M.log $G "--cpunodebind=0 --localalloc" $CORES_PER_NODE \
    -seq-only -cust-reps 5 -queries 1000000 $O $M
  evalp $LOG_DIR/eval/$G.par.$M.log $G "--interleave=all --physcpubind=$(cpus $THREADS)" $THREADS \
    -par-only -cust-reps 5 -cust-threads $THREADS $O $M
}

# order hash, ordering time (s) and peak memory (GB) of a planarcutter log
hash_of() {
  grep -m1 -o '^\[order\] hash [0-9a-f]*' $1 2>/dev/null | awk '{print $3}'
}

nd_time() {
  grep -m1 -oE '^\[time\] ordering [0-9.]+s' $1 2>/dev/null | grep -oE '[0-9.]+'
}

maxrss_gb() {
  grep -m1 -oE '^\[rusage\] maxrss [0-9]+' $1 2>/dev/null | awk '{printf "%.2f", $3 / 1048576}'
}

# hash_check LOG REFERENCE_LOG: do both logs report the same order?
hash_check() {
  local h r
  h=$(hash_of $1)
  r=$(hash_of $2)
  if [ -n "$h" ] && [ "$h" = "$r" ]; then
    echo "hash ok"
  else
    echo "HASH MISMATCH ${h:-NONE} vs ${r:-NONE}"
  fi
}
