# PlanarCutter build. Needs GCC >= 12 (C++20) and OpenMP.
#   make          everything in build/ except osm2bin
#   make osm      build/osm2bin (OpenStreetMap extracts to .bin; needs zlib)
#   make clean
CXX ?= g++
# RHEL / Rocky 8: the system g++ is too old, use gcc-toolset-14 when it is installed
ifneq ($(wildcard /opt/rh/gcc-toolset-14/root/usr/bin/g++),)
  CXX := /opt/rh/gcc-toolset-14/root/usr/bin/g++
endif
CXXFLAGS := -O3 -march=native -std=c++20 -DNDEBUG -Wall -Wno-sign-compare -Wno-unused-function
INC      := -I. -isystem third_party/parlaylib -isystem third_party/RoutingKit/include
LDLIBS   := -pthread

# the modules of planarcutter (src/<directory>/<module>.cc), in link order
SRC     := util/common graph/graph graph/embedding separator/piece separator/candidates separator/tunneling \
           separator/refine separator/separator nd/nd graph/contraction util/profile main
# headers of planarcutter (src/cch/ is not part of it)
HDR     := $(filter-out src/cch/%,$(wildcard src/*/*.h))
OBJ     := $(SRC:%=build/obj/%.o)
OBJ_SEQ := $(SRC:%=build/obj_seq/%.o)
# RoutingKit; its OSM loader (osm_*.cpp, needs zlib) is linked by osm2bin only
RK_OSM  := $(wildcard third_party/RoutingKit/src/osm_*.cpp)
RK_SRC  := $(filter-out $(RK_OSM),$(wildcard third_party/RoutingKit/src/*.cpp))
RK_OBJ  := $(RK_SRC:third_party/RoutingKit/src/%.cpp=build/rk/%.o)
RK_OSM_OBJ := $(RK_OSM:third_party/RoutingKit/src/%.cpp=build/rk/%.o)
RK_LIB  := build/librk.a
# headers the evaluation and the tools are rebuilt for
TOOL_HDR := tools/tool_util.h src/graph/graph.h src/util/common.h
# objects of src/ that the evaluation and the tools link
TOOL_OBJ := build/obj/graph/graph.o build/obj/util/common.o
# the parallel CCH construction (src/cch/, OpenMP), linked by the tools that build a CCH with it
CCH_HDR  := src/cch/parallel_cch_build.h
CCH_OBJ  := build/obj/cch/parallel_cch_build.o

all: build/planarcutter build/planarcutter_seq build/planarcutter_eval \
     build/root_sep build/cch_mem build/cch_build build/rank_query build/bin2metis build/ranks2order \
     build/graph2bin
osm: build/osm2bin

# RoutingKit, with OpenMP for the parallel CCH customization
build/rk/%.o: third_party/RoutingKit/src/%.cpp
	@mkdir -p $(@D)
	$(CXX) -O3 -march=native -ffast-math -std=c++20 -DNDEBUG -fopenmp -Ithird_party/RoutingKit/include -c $< -o $@
# its OSM loader with IEEE arithmetic and no implicit fused multiply-adds, so that osm2bin extracts the same graph
# (down to the last bit of every travel time) with any compiler on any machine
build/rk/osm_%.o: third_party/RoutingKit/src/osm_%.cpp
	@mkdir -p $(@D)
	$(CXX) -O3 -std=c++20 -ffp-contract=off -DNDEBUG -Ithird_party/RoutingKit/include -c $< -o $@
$(RK_LIB): $(RK_OBJ)
	rm -f $@; ar rcs $@ $^

# planarcutter: parallel (ParlayLib scheduler) and sequential (-DPARLAY_SEQUENTIAL, no scheduler)
build/obj/%.o: src/%.cc $(HDR)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(INC) -c $< -o $@
build/obj_seq/%.o: src/%.cc $(HDR)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -DPARLAY_SEQUENTIAL $(INC) -c $< -o $@
build/planarcutter: $(OBJ) $(RK_LIB)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDLIBS)
build/planarcutter_seq: $(OBJ_SEQ) $(RK_LIB)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDLIBS)

# the parallel CCH construction (this explicit rule takes precedence over the pattern rule of build/obj)
$(CCH_OBJ): src/cch/parallel_cch_build.cc $(CCH_HDR)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -fopenmp $(INC) -c $< -o $@

# evaluation and tools
build/planarcutter_eval: tools/planarcutter_eval.cc $(CCH_OBJ) $(TOOL_OBJ) $(RK_LIB) $(TOOL_HDR) $(CCH_HDR)
	$(CXX) $(CXXFLAGS) $(INC) -o $@ $(filter-out %.h,$^) -fopenmp $(LDLIBS)

build/root_sep: tools/root_sep.cc
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -o $@ $<
build/cch_mem: tools/cch_mem.cc $(RK_LIB) $(TOOL_HDR)
	$(CXX) $(CXXFLAGS) $(INC) -o $@ $(filter-out %.h,$^) -fopenmp $(LDLIBS)
build/cch_build: tools/cch_build.cc $(CCH_OBJ) $(TOOL_OBJ) $(RK_LIB) $(TOOL_HDR) $(CCH_HDR)
	$(CXX) $(CXXFLAGS) $(INC) -o $@ $(filter-out %.h,$^) -fopenmp $(LDLIBS)
build/rank_query: tools/rank_query.cc $(CCH_OBJ) $(TOOL_OBJ) $(RK_LIB) $(TOOL_HDR) $(CCH_HDR)
	$(CXX) $(CXXFLAGS) $(INC) -o $@ $(filter-out %.h,$^) -fopenmp $(LDLIBS)
build/bin2metis: tools/bin2metis.cc $(TOOL_HDR)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(INC) -o $@ $< $(LDLIBS)
build/ranks2order: tools/ranks2order.cc
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -o $@ $<
# the converters of scripts/get_graphs.sh: no implicit fused multiply-adds, so that the edge lengths are the same on
# every machine (the MD5 sums of the paper's graphs are checked)
build/graph2bin: tools/graph2bin.cc
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -ffp-contract=off -o $@ $<
build/osm2bin: tools/osm2bin.cc $(RK_OSM_OBJ) $(RK_LIB)
	$(CXX) $(CXXFLAGS) -ffp-contract=off $(INC) -o $@ $^ -lz $(LDLIBS)

clean:
	rm -rf build
.PHONY: all osm clean
