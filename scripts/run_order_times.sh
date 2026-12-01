#!/bin/bash
# Ordering time of planarcutter and its variants: one run each on all graphs, the variants of a graph back to back.
# Resumable. Logs: results/logs/otime/<graph>.<variant>.log; orders: $VARIANT_ORDER_DIR/<graph>.<variant>.order.
#
#   VARIANTS   default "main plain tunnel u20 u40 u60 4x3 4x2"
#     main     the defaults: 8 directions x slab fractions {0.15, 0.25, 0.35} on pieces of weight >= 10k
#     plain    no tunneling, no refinement, inertial-flow fallback
#     tunnel   tunneling, no refinement
#     u20, u40, u60   one refinement band width for every refined piece
#     4x3, 4x2, 4x1   4 directions with 3, 2 or 1 slab fractions (4x1 = the candidates of inertial flow)
#   REF_DIR    log directory of an earlier run (optional): the order hashes are compared with its logs
set -u
source "$(dirname "$0")/env.sh"
L=$LOG_DIR/otime
VARIANT_ORDER_DIR=${VARIANT_ORDER_DIR:-$ORDER_DIR/variants}
VARIANTS=${VARIANTS:-"main plain tunnel u20 u40 u60 4x3 4x2"}
REF_DIR=${REF_DIR:-}
mkdir -p $L $VARIANT_ORDER_DIR

# flags VARIANT: its planarcutter options
flags() {
  case $1 in
    main) echo "" ;;
    plain) echo "-tunnel 0 -refine 0 -if-fallback 1" ;;
    tunnel) echo "-refine 0" ;;
    u20) echo "-band-small 20 -band-big 20" ;;
    u40) echo "-band-small 40 -band-big 40" ;;
    u60) echo "-band-small 60 -band-big 60" ;;
    4x3) echo "-wide-dirs 4 -wide-fractions 0.15,0.25,0.35" ;;
    4x2) echo "-wide-dirs 4 -wide-fractions 0.25,0.33" ;;
    4x1) echo "-wide-dirs 4 -wide-fractions 0.2" ;;
    *) echo "unknown variant $1" >&2; exit 1 ;;
  esac
}

# ref GRAPH VARIANT: the log of the same run below REF_DIR
ref() {
  case $2 in
    main) echo $REF_DIR/time/r1/$1.log ;;
    *) echo $REF_DIR/otime/$1.$2.log ;;
  esac
}

for V in $VARIANTS; do
  flags $V > /dev/null || exit 1
done
check_setup $GRAPHS

echo "=== ordering times $(date) | $VARIANTS | logs $L | orders $VARIANT_ORDER_DIR"
for G in $GRAPHS; do
  for V in $VARIANTS; do
    F=$L/$G.$V.log
    planarcutter $F $G $(flags $V) -o $VARIANT_ORDER_DIR/$G.$V.order
    h=$(hash_of $F)
    chk=""
    [ -n "$REF_DIR" ] && chk=" | $(hash_check $F $(ref $G $V))"
    echo "T $G $V | ordering $(nd_time $F) s | mem $(maxrss_gb $F) GB | hash ${h:-NONE}$chk | $(date +%T)"
  done
done
finish
