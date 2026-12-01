#!/bin/bash
# Gets the 16 road graphs of the paper as $GRAPH_DIR/<graph>.bin (default data/), the files the paper used: every .bin
# is checked against its MD5 sum below. Resumable: a graph whose .bin is there and correct is skipped.
#
#   scripts/get_graphs.sh [GRAPH ...]      default: $GRAPHS (all 16)
#
# GRAPH_SOURCE=zenodo (default) downloads the .bin files, compressed with xz, from the Zenodo record of the paper
# (GRAPH_URL). GRAPH_SOURCE=original downloads the original data and converts it:
#   NY FLA CAL E W CTR USA   9th DIMACS Challenge, distance graphs (USA-road-d), converted by build/graph2bin dimacs
#   germany asia europe      10th DIMACS Challenge street graphs (<graph>.osm), from the copy in the SuiteSparse
#                            collection, converted by build/graph2bin mtx. The original METIS files (<graph>.osm.graph
#                            and .osm.xyz) give the same graph: build/graph2bin metis.
#   australia south-america africa north-america europe-osm planet
#                            OpenStreetMap: the Geofabrik extracts and the planet file of the dates below, converted by
#                            build/osm2bin (RoutingKit's car graph). Geofabrik no longer offers the extracts of
#                            north-america (2026-09-14) and europe (2026-10-08); for those two graphs, put the .osm.pbf
#                            files into PBF_DIR or use the Zenodo record.
#
# Settings (environment):
#   GRAPH_DIR        where the .bin files go (env.sh; default data/)
#   GRAPH_SOURCE     zenodo (default) or original
#   GRAPH_URL        URL of a directory with the <graph>.bin.xz files (default: the Zenodo record ZENODO_RECORD)
#   DOWNLOAD_DIR     downloads (default $GRAPH_DIR/download); removed after a successful conversion unless
#                    KEEP_DOWNLOADS=1
#   PBF_DIR          where to look for .osm.pbf files before downloading them (default $DOWNLOAD_DIR)
#   DIMACS9_URL, SUITESPARSE_URL, GEOFABRIK_URL, PLANET_URL   the locations of the original data
#
# Sizes: the 16 .bin files take 23 GB, 7 GB compressed. The original OpenStreetMap data is large (planet 95 GB, europe
# 35 GB, north-america 19 GB), and so are the time and memory of its conversion (africa, an 8 GB extract: 5 minutes
# and 10 GB; planet: 50 minutes and 52 GB); the DIMACS graphs are small.
set -u
source "$(dirname "$0")/env.sh"
GRAPH_SOURCE=${GRAPH_SOURCE:-zenodo}
ZENODO_RECORD=${ZENODO_RECORD:-24706525}   # the record of the paper's graphs, doi:10.5281/zenodo.24706525
GRAPH_URL=${GRAPH_URL:-${ZENODO_RECORD:+https://zenodo.org/records/$ZENODO_RECORD/files}}
DOWNLOAD_DIR=${DOWNLOAD_DIR:-$GRAPH_DIR/download}
PBF_DIR=${PBF_DIR:-$DOWNLOAD_DIR}
DIMACS9_URL=${DIMACS9_URL:-https://www.diag.uniroma1.it/challenge9/data/USA-road-d}
SUITESPARSE_URL=${SUITESPARSE_URL:-https://sparse.tamu.edu/MM/DIMACS10}
GEOFABRIK_URL=${GEOFABRIK_URL:-https://download.geofabrik.de}
PLANET_URL=${PLANET_URL:-https://planet.openstreetmap.org/pbf}
KEEP_DOWNLOADS=${KEEP_DOWNLOADS:-0}

# graph | source | file of the source | MD5 of the .bin
TABLE='
NY            | dimacs9  | USA-road-d.NY                          | 95fd4f622aeb68e6aabc8fae5b73621d
FLA           | dimacs9  | USA-road-d.FLA                         | 743a522abc4cd44e96aed43c176f428a
CAL           | dimacs9  | USA-road-d.CAL                         | df89031f8e88d3cf9a5fa732fdc2b7ad
E             | dimacs9  | USA-road-d.E                           | 437bed79f618c2e48cb4eb97dc3df5fa
W             | dimacs9  | USA-road-d.W                           | 3ac8a4bf43c50925d172169188ce4893
CTR           | dimacs9  | USA-road-d.CTR                         | df61f50bbf69a01eb1d5698b19ce08da
USA           | dimacs9  | USA-road-d.USA                         | a705eb3a0bc3d3f5ea3145be52cdd1cb
germany       | dimacs10 | germany_osm                            | b52a886e561abb59820d245d06078813
asia          | dimacs10 | asia_osm                               | 341945e3f3286f1c8250a724f77193ca
europe        | dimacs10 | europe_osm                             | 0a096af1ca8b12d0579cca21439e557f
australia     | osm      | australia-oceania/australia-261001     | a10638a4dca449999b746d5be130fccc
south-america | osm      | south-america-261001                   | 695293a673373b37a43f8ac2c3b2c986
africa        | osm      | africa-261001                          | 7821af68f60ad3f0a07e588f3c871129
north-america | osm      | north-america-260914                   | 1f9f41108c89f205cd64ddf9aa366cbc
europe-osm    | osm      | europe-261008                          | 3f92133e665a16c41e601271241b4a7e
planet        | planet   | planet-261005                          | ffaa2b1c29a59ec433d0b9a35cc0d79a
'

FAILED=""

# field GRAPH COLUMN: a column (2 = source, 3 = file, 4 = MD5) of the row of GRAPH
field() {
  awk -F'|' -v g="$1" -v c="$2" '{gsub(/ /, "", $1)} $1 == g {gsub(/ /, "", $c); print $c}' <<< "$TABLE"
}

fail() {
  echo "  FAILED: $*" >&2
  FAILED="$FAILED $G"
}

# fetch URL FILE: download (resumed if a partial download is there)
fetch() {
  [ -s "$2" ] && return 0
  mkdir -p "$(dirname "$2")"
  echo "  download $1"
  if curl -fL --progress-bar --retry 3 --retry-delay 10 -C - -o "$2.part" "$1"; then
    mv "$2.part" "$2"
  else
    rm -f "$2.part"
    return 1
  fi
}

# tool NAME: builds build/NAME if needed (osm2bin: make osm)
tool() {
  [ -x $BIN/$1 ] && return 0
  if [ $1 = osm2bin ]; then
    make -C $ROOT osm > /dev/null || { echo "  building osm2bin failed (it needs zlib)" >&2; return 1; }
  else
    make -C $ROOT build/$1 > /dev/null || return 1
  fi
}

md5_of() {
  md5sum < "$1" | cut -c1-32
}

# build_dimacs9 GRAPH FILE OUT
build_dimacs9() {
  local D=$DOWNLOAD_DIR/dimacs9 x
  for x in gr co; do
    if ! fetch $DIMACS9_URL/$2.$x.gz $D/$2.$x.gz; then
      echo "  $DIMACS9_URL did not deliver $2.$x.gz. Use GRAPH_SOURCE=zenodo, or put $2.gr.gz and" \
        "$2.co.gz (from the 9th DIMACS Challenge) into $D" >&2
      return 1
    fi
  done
  tool graph2bin || return 1
  gzip -dc $D/$2.gr.gz > $D/$2.gr && gzip -dc $D/$2.co.gz > $D/$2.co &&
    $BIN/graph2bin dimacs $D/$2.gr $D/$2.co $3
  local status=$?
  rm -f $D/$2.gr $D/$2.co
  [ $status = 0 ] && [ $KEEP_DOWNLOADS = 0 ] && rm -f $D/$2.gr.gz $D/$2.co.gz
  return $status
}

# build_dimacs10 GRAPH FILE OUT: the SuiteSparse archive holds FILE/FILE.mtx and FILE/FILE_coord.mtx
build_dimacs10() {
  local D=$DOWNLOAD_DIR/dimacs10
  if ! fetch $SUITESPARSE_URL/$2.tar.gz $D/$2.tar.gz; then
    echo "  $SUITESPARSE_URL did not deliver $2.tar.gz. Use GRAPH_SOURCE=zenodo, or put $2.tar.gz" \
      "(SuiteSparse, Matrix Market format) into $D" >&2
    return 1
  fi
  tool graph2bin || return 1
  tar -xzf $D/$2.tar.gz -C $D && $BIN/graph2bin mtx $D/$2/$2.mtx $D/$2/$2_coord.mtx $3
  local status=$?
  rm -rf $D/$2
  [ $status = 0 ] && [ $KEEP_DOWNLOADS = 0 ] && rm -f $D/$2.tar.gz
  return $status
}

# build_osm GRAPH FILE OUT SOURCE: FILE is the path of the extract below GEOFABRIK_URL (or PLANET_URL)
build_osm() {
  local name=$(basename $2).osm.pbf url pbf downloaded=0
  [ $4 = planet ] && url=$PLANET_URL/$name || url=$GEOFABRIK_URL/$2.osm.pbf
  pbf=$PBF_DIR/$name
  if [ ! -s $pbf ]; then
    pbf=$DOWNLOAD_DIR/osm/$name
    if ! fetch $url $pbf; then
      echo "  $url is not available. Use GRAPH_SOURCE=zenodo, or put $name into PBF_DIR ($PBF_DIR)" >&2
      return 1
    fi
    downloaded=1
    # the MD5 sum both servers publish next to the file
    if fetch $url.md5 $pbf.md5; then
      [ "$(cut -c1-32 $pbf.md5)" = "$(md5_of $pbf)" ] || { echo "  $name: MD5 mismatch" >&2; rm -f $pbf; return 1; }
    fi
  fi
  tool osm2bin || return 1
  echo "  osm2bin $pbf"
  /usr/bin/time -f "  osm2bin: %e s, %M KB" $BIN/osm2bin $pbf $3 || return 1
  [ $downloaded = 1 ] && [ $KEEP_DOWNLOADS = 0 ] && rm -f $pbf $pbf.md5
  return 0
}

# get_xz GRAPH OUT: the compressed .bin from GRAPH_URL
get_xz() {
  local xzf=$DOWNLOAD_DIR/zenodo/$1.bin.xz
  local query=""
  [[ $GRAPH_URL == https://zenodo.org/* ]] && query="?download=1"
  fetch "$GRAPH_URL/$1.bin.xz$query" $xzf || return 1
  xz -dc $xzf > $2 || return 1
  [ $KEEP_DOWNLOADS = 0 ] && rm -f $xzf
  return 0
}

case $GRAPH_SOURCE in
  zenodo)
    commands="curl md5sum xz"
    if [ -z "$GRAPH_URL" ]; then
      echo "the Zenodo record of the graphs is not set (ZENODO_RECORD); set GRAPH_URL, or use" \
        "GRAPH_SOURCE=original" >&2
      exit 1
    fi ;;
  original) commands="curl md5sum gzip tar make" ;;
  *) echo "GRAPH_SOURCE must be zenodo or original" >&2; exit 1 ;;
esac
for cmd in $commands; do
  command -v $cmd > /dev/null || { echo "missing: the command $cmd" >&2; exit 1; }
done
mkdir -p $GRAPH_DIR
LIST=${*:-$GRAPHS}
for G in $LIST; do
  if [ -z "$(field $G 2)" ]; then
    echo "unknown graph $G (known:$(awk -F'|' 'NF > 1 {gsub(/ /, "", $1); printf " %s", $1}' <<< "$TABLE"))" >&2
    exit 1
  fi
done

for G in $LIST; do
  SRC=$(field $G 2)
  FILE=$(field $G 3)
  MD5=$(field $G 4)
  OUT=$GRAPH_DIR/$G.bin
  [ $GRAPH_SOURCE = zenodo ] && echo "=== $G $(date +%T)" || echo "=== $G ($SRC $FILE) $(date +%T)"
  if [ -s $OUT ]; then
    if [ "$(md5_of $OUT)" = $MD5 ]; then
      echo "  $OUT is there and correct"
    else
      fail "$OUT is there but its MD5 sum differs from the paper's; remove it to get it again"
    fi
    continue
  fi
  if [ $GRAPH_SOURCE = zenodo ]; then
    get_xz $G $OUT.tmp || { rm -f $OUT.tmp; fail "download from $GRAPH_URL"; continue; }
  else
    case $SRC in
      dimacs9) build_dimacs9 $G $FILE $OUT.tmp ;;
      dimacs10) build_dimacs10 $G $FILE $OUT.tmp ;;
      osm|planet) build_osm $G $FILE $OUT.tmp $SRC ;;
    esac || { rm -f $OUT.tmp; fail "could not build $OUT"; continue; }
  fi
  if [ "$(md5_of $OUT.tmp)" = $MD5 ]; then
    mv $OUT.tmp $OUT
    echo "  $OUT: MD5 ok"
  else
    mv $OUT.tmp $OUT.mismatch
    fail "the MD5 sum of the new file differs from the paper's (kept as $OUT.mismatch)"
  fi
done

rmdir $DOWNLOAD_DIR/* $DOWNLOAD_DIR 2> /dev/null
if [ -n "$FAILED" ]; then
  echo "=== FAILED:$FAILED" >&2
  exit 1
fi
echo "=== all graphs in $GRAPH_DIR"
