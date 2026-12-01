#!/bin/bash
# ParMETIS nested dissection (ParMETIS_V3_NodeND, default options) on all graphs, one run each, then the CCH
# evaluation of its orders (as run_experiments.sh B). Resumable.
#
#   PARMETIS_RANKS   MPI ranks, default $THREADS (one per core); several values are possible
#   PARMETIS_SRC     ParMETIS source tree (required to build tools/parmetis_nd.c; not bundled)
#   METIS_PREFIX     install prefix of the 64-bit METIS and GKlib that ParMETIS links (required for the build)
#   PARMETIS_BUILD   build directory (default build/parmetis)
#   MPI_HOME         MPI installation, if mpicc / mpirun are not on PATH
#
# Input: the METIS graphs written by run_nd_baselines.sh ($METIS_GRAPH_DIR). The time is that of the NodeND call
# alone (tools/parmetis_nd.c); reading and writing files is not timed.
# Logs: results/logs/ndbase/<graph>.parmetis.p<P>.log, results/logs/eval/<graph>.{seq,par}.parmetis.log.
# Orders: $ORDER_DIR/<graph>.parmetis.order ($THREADS ranks), $ORDER_DIR/<graph>.parmetis.p<P>.order (other P).
set -u
source "$(dirname "$0")/env.sh"
L=$LOG_DIR/ndbase
METIS_GRAPH_DIR=${METIS_GRAPH_DIR:-$ROOT/results/metis_graphs}
PARMETIS_BUILD=${PARMETIS_BUILD:-$ROOT/build/parmetis}
X=$PARMETIS_BUILD/parmetis_nd
mkdir -p $L $LOG_DIR/eval
check_setup $GRAPHS

if [ -n "${MPI_HOME:-}" ]; then
  export PATH=$MPI_HOME/bin:$PATH
  export LD_LIBRARY_PATH=$MPI_HOME/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
fi

# build ParMETIS and the timed driver once
if [ ! -x $X ]; then
  SRC=${PARMETIS_SRC:?set PARMETIS_SRC to the ParMETIS source tree}
  PREFIX=${METIS_PREFIX:?set METIS_PREFIX to the install prefix of METIS and GKlib}
  mkdir -p $(dirname $PARMETIS_BUILD)
  cmake -S $SRC -B $PARMETIS_BUILD -DCMAKE_C_COMPILER=mpicc -DGKLIB_PATH=$PREFIX -DMETIS_PATH=$PREFIX \
    -DCMAKE_EXE_LINKER_FLAGS=-L$PREFIX/lib64 > $PARMETIS_BUILD.cfg.log 2>&1
  make -C $PARMETIS_BUILD -j32 > $PARMETIS_BUILD.make.log 2>&1
  mpicc -std=c99 -fno-strict-aliasing -march=native -O3 -DNDEBUG -DNDEBUG2 -DLINUX -D_FILE_OFFSET_BITS=64 \
    -I$SRC/programs -I$SRC/libparmetis -I$SRC/include -I$PREFIX/include \
    $ROOT/tools/parmetis_nd.c $PARMETIS_BUILD/programs/CMakeFiles/pm_pometis.dir/io.c.o \
    $PARMETIS_BUILD/libparmetis/libparmetis.a -L$PREFIX/lib64 -lmetis -lGKlib -lm -o $X || exit 1
fi

echo "=== ParMETIS ordering $(date)"
for G in $GRAPHS; do
  MG=$METIS_GRAPH_DIR/$G.graph
  for P in ${PARMETIS_RANKS:-$THREADS}; do
    F=$L/$G.parmetis.p$P.log
    O=$ORDER_DIR/$G.parmetis.order
    [ $P = $THREADS ] || O=$ORDER_DIR/$G.parmetis.p$P.order
    if ! grep -q '^\[parmetis\] ordering' $F 2>/dev/null; then
      prep
      /usr/bin/time -f "$RUSAGE" timeout 86400 mpirun -np $P --bind-to core --map-by core $X $MG > $F 2>&1
      report $F $?
      $BIN/ranks2order $MG.order.$P $O >> $F 2>&1 && rm -f $MG.order.$P
    fi
    say "$G p=$P | $(grep -m1 -oE 'ordering [0-9.]+ s' $F || echo FAILED) | $(grep -h '^\[rusage\]' $F)"
  done
done

echo "=== ParMETIS evaluation $(date)"
for G in $GRAPHS; do
  O=$(base_order $G parmetis)
  [ -s $O ] || continue
  eval_timing $G $O parmetis
  F=$LOG_DIR/eval/$G.seq.parmetis.log
  say "$G | $(grep -h -oE 'exact search space [0-9.]+' $F) | $(grep -h -oE 'query [0-9.]+us' $F)"
done
finish
