# Builds the kernel comparison harness $(OUT)/kcmp-harness-$(SIMD)-$(TAG).
#   make SIMD=avx2|sse41 TAG=<name of the build> OUT=<dir>
# The libraries are the git repositories in DEPS, each on its kcmp branch. Nothing is
# written into them: the objects, the protobuf sources of GraphAligner and the cargo target
# directory of POASTA go to BUILD.
# dozeu and GSSW are compiled with the flags of the vg build (-O3 -march=native, GSSW with
# -fno-strict-aliasing; see bench/patches/gssw-no-strict-aliasing.md). abPOA and SPOA choose their
# vector width from the compiler flags, so SIMD limits what -march=native offers them: avx2 turns
# off AVX-512, sse41 turns off AVX and above.
DEPS ?= ../../kcmp
SIMD ?= avx2
OUT ?= .
BUILD ?= ../../.build/kcmp-harness-$(SIMD)
ifeq ($(TAG),)
$(error TAG is not set)
endif

CC ?= gcc
CXX ?= g++
OPT = -O3 -march=native
ifeq ($(SIMD),avx2)
LIMIT = -mno-avx512f
else ifeq ($(SIMD),sse41)
LIMIT = -mno-avx
else
$(error SIMD must be avx2 or sse41)
endif

ABPOA_SRC = abpoa_align abpoa_graph abpoa_plot abpoa_seed abpoa_seq abpoa_output abpoa_simd kalloc kstring utils abpoa_align_simd
SPOA_SRC = alignment_engine graph simd_alignment_engine_dispatcher sisd_alignment_engine
ABPOA_OBJ = $(addprefix $(BUILD)/abpoa/,$(addsuffix .o,$(ABPOA_SRC)))
SPOA_OBJ = $(addprefix $(BUILD)/spoa/,$(addsuffix .o,$(SPOA_SRC)))
GA_SRC = AlignmentGraph GraphAlignerWrapper AlignmentCorrectnessEstimation ThreadReadAssertion CommonUtils vg.pb
GA_OBJ = $(BUILD)/graphaligner.o $(addprefix $(BUILD)/ga/,$(addsuffix .o,$(GA_SRC)))
# GraphAligner's own flags (its makefile) with -march=native
GA_FLAGS = -std=c++14 $(OPT) -g -I. -I$(BUILD)/ga -I$(GA)/src -I$(GA)/concurrentqueue -I$(GA)/BBHash -I$(GA)/zstr/src \
	-I$(GA)/parallel-hashmap/parallel_hashmap/ `pkg-config --cflags protobuf libsparsehash` -fopenmp -Wno-unused-parameter
GA = $(DEPS)/GraphAligner
OBJ = $(BUILD)/harness.o $(BUILD)/rescore.o $(BUILD)/gssw.o $(ABPOA_OBJ) $(SPOA_OBJ) $(GA_OBJ)

all: $(OUT)/kcmp-harness-$(SIMD)-$(TAG)

POASTA_LIB = $(BUILD)/poasta/release/libpoasta.a

$(OUT)/kcmp-harness-$(SIMD)-$(TAG): $(OBJ) $(POASTA_LIB)
	$(CXX) $(OPT) -static -fopenmp -o $@ $(OBJ) $(POASTA_LIB) `pkg-config --libs --static protobuf` -lz -lm -lpthread -ldl

# POASTA's release profile for the host CPU, with the tracing events compiled out (its feature for
# benchmark builds).
$(POASTA_LIB): $(DEPS)/poasta/src/kcmp.rs
	cd $(DEPS)/poasta && RUSTFLAGS="-C target-cpu=native" cargo build --release --lib --features disable_tracing \
		--target-dir $(abspath $(BUILD))/poasta

$(BUILD)/harness.o: harness.cpp problem.h kcmp_probe.h | $(BUILD)/spoa
	$(CXX) -std=c++17 $(OPT) -Wno-cast-user-defined -c -I$(DEPS)/dozeu -I$(DEPS)/gssw/src \
		-I$(DEPS)/abPOA/include -I$(DEPS)/spoa/include -o $@ harness.cpp

$(BUILD)/rescore.o: rescore.cpp problem.h | $(BUILD)/spoa
	$(CXX) -std=c++17 $(OPT) -c -o $@ rescore.cpp

$(BUILD)/gssw.o: $(DEPS)/gssw/src/gssw.c | $(BUILD)/spoa
	$(CC) -Wall -O3 -g -fno-strict-aliasing -march=native -c -o $@ $<

# abPOA's own flags (its Makefile), with the vector width fixed by the compiler flags instead of
# its runtime dispatch.
$(BUILD)/abpoa/%.o: $(DEPS)/abPOA/src/%.c | $(BUILD)/abpoa
	$(CC) $(OPT) $(LIMIT) -Wall -Wno-unused-function -Wno-misleading-indentation -DUSE_SIMDE \
		-DSIMDE_ENABLE_NATIVE_ALIASES -I. -I$(DEPS)/abPOA/include -c -o $@ $<

$(BUILD)/spoa/%.o: $(DEPS)/spoa/src/%.cpp | $(BUILD)/spoa
	$(CXX) -std=c++17 $(OPT) $(LIMIT) -I. -I$(DEPS)/spoa/include -c -o $@ $<

$(BUILD)/graphaligner.o: graphaligner.cpp problem.h kcmp_probe.h $(BUILD)/ga/vg.pb.h | $(BUILD)/ga
	$(CXX) $(GA_FLAGS) -c -o $@ graphaligner.cpp

$(BUILD)/ga/%.o: $(GA)/src/%.cpp kcmp_probe.h $(BUILD)/ga/vg.pb.h | $(BUILD)/ga
	$(CXX) $(GA_FLAGS) -c -o $@ $<

$(BUILD)/ga/vg.pb.o: $(BUILD)/ga/vg.pb.cc | $(BUILD)/ga
	$(CXX) $(GA_FLAGS) -c -o $@ $<

$(BUILD)/ga/vg.pb.cc $(BUILD)/ga/vg.pb.h: $(GA)/src/vg.proto | $(BUILD)/ga
	protoc -I=$(GA)/src --cpp_out=$(BUILD)/ga $<

$(BUILD)/abpoa $(BUILD)/spoa $(BUILD)/ga:
	mkdir -p $@

clean:
	rm -rf $(BUILD)

.PHONY: all clean
