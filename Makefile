# ==== Toolchain detection ====
# The platform selects the toolchain automatically:
#   Linux  -> intel       (mpiicpx, cluster modules; the default on main)
#   Darwin -> appleclang  (Homebrew open-mpi + netcdf/boost/libomp)
#
# Both toolchains build through an MPI C++ wrapper: the routing code calls MPI
# unconditionally (src/main.cpp, src/boundary_exchange.hpp).
#
# Overrides, all settable on the command line:
#   make TOOLCHAIN=intel|appleclang   force a toolchain
#   make CXX=g++-15                   force a compiler (env CXX works too)
#   make NETCDF_PATH=/path/to/netcdf  skip nc-config discovery
#   make BOOST_PATH=... LIBOMP_PATH=... BREW_PREFIX=...   (appleclang only)
#   make ARCH_FLAGS=-xHost            build for a non-Sapphire-Rapids Intel node
# Run `make config` to print what was detected, including which MPI wrapper.

UNAME_S := $(shell uname -s)

ifeq ($(UNAME_S),Darwin)
  TOOLCHAIN ?= appleclang
else ifeq ($(UNAME_S),Linux)
  TOOLCHAIN ?= intel
else
  $(error Unsupported platform '$(UNAME_S)'. Run: make TOOLCHAIN=appleclang  or  make TOOLCHAIN=intel)
endif

# ==== Compiler ====
# `CXX ?=` cannot be used here: make predefines CXX, so its origin is "default"
# and ?= would never assign. Testing the origin also lets an environment or
# command-line CXX win.
ifeq ($(origin CXX),default)
  ifeq ($(TOOLCHAIN),appleclang)
    CXX := mpicxx
  else
    CXX := mpiicpx
  endif
endif

# ==== Per-toolchain flags ====
ifeq ($(TOOLCHAIN),intel)

  ARCH_FLAGS ?= -xSapphireRapids
  DIAG_FLAGS ?= -qopt-report-phase=vec -qopt-prefetch -Rpass=loop-vectorize -Rpass=inline
  CXXFLAGS := -O3 -ipo -fp-model fast=2 -qopenmp -fma $(ARCH_FLAGS) $(DIAG_FLAGS) -DNDEBUG -std=c++17

  # -qopenmp above covers both compiling and linking (the link rule uses CXXFLAGS).
  OMP_CPPFLAGS :=
  OMP_LDFLAGS  :=

  # Boost headers come from the module environment (CPATH), so no -I is needed.
  # Boost.odeint is header-only; -lboost_system is kept to match the cluster
  # build that this branch inherited.
  BOOST_CPPFLAGS :=
  BOOST_LDFLAGS  := -lboost_system

else ifeq ($(TOOLCHAIN),appleclang)

  # Homebrew prefix (arm64: /opt/homebrew, Intel Mac: /usr/local).
  BREW_PREFIX ?= $(shell brew --prefix 2>/dev/null)
  BOOST_PATH  ?= $(BREW_PREFIX)/opt/boost
  LIBOMP_PATH ?= $(BREW_PREFIX)/opt/libomp

  CXXFLAGS := -O3 -ffast-math -std=c++17 -DNDEBUG

  # Apple clang needs libomp from Homebrew.
  OMP_CPPFLAGS := -Xpreprocessor -fopenmp -I$(LIBOMP_PATH)/include
  OMP_LDFLAGS  := -L$(LIBOMP_PATH)/lib -lomp

  BOOST_CPPFLAGS := -I$(BOOST_PATH)/include
  BOOST_LDFLAGS  :=

else
  $(error Unknown TOOLCHAIN '$(TOOLCHAIN)'. Valid values: intel, appleclang)
endif

# ==== NetCDF ====
# An explicit NETCDF_PATH wins (the cluster netcdf module sets it); otherwise
# ask nc-config, which tracks Homebrew version bumps automatically.
ifneq ($(NETCDF_PATH),)
  NETCDF_LIBDIR   := $(if $(wildcard $(NETCDF_PATH)/lib64),$(NETCDF_PATH)/lib64,$(NETCDF_PATH)/lib)
  NETCDF_CPPFLAGS := -I$(NETCDF_PATH)/include
  NETCDF_LDFLAGS  := -L$(NETCDF_LIBDIR) -lnetcdf
else
  NC_CONFIG := $(shell command -v nc-config 2>/dev/null)
  ifeq ($(NC_CONFIG),)
    $(error Cannot locate NetCDF. Load the netcdf module, put nc-config on PATH, or run: make NETCDF_PATH=/path/to/netcdf)
  endif
  NETCDF_CPPFLAGS := $(shell $(NC_CONFIG) --cflags)
  NETCDF_LDFLAGS  := $(shell $(NC_CONFIG) --libs)
endif

# ==== Composed flags ====
CPPFLAGS := $(NETCDF_CPPFLAGS) $(BOOST_CPPFLAGS) $(OMP_CPPFLAGS)
LDFLAGS  := $(BOOST_LDFLAGS) $(NETCDF_LDFLAGS) $(OMP_LDFLAGS)

# ==== Build and Binary Directories ====
BUILD_DIR := build
BIN_DIR := bin

# ==== Optional GPU level-0 solver ====
# `make USE_GPU=1` compiles src/models/level0_gpu.cu and offloads level-0 links to
# CUDA. Default 0, so a plain `make` is the CPU-only build on both toolchains.
USE_GPU ?= 0
ifeq ($(USE_GPU),1)
  NVCC := nvcc
  CXXFLAGS += -DUSE_GPU_LEVEL0
  NVCCFLAGS := -O3 -std=c++17 --expt-relaxed-constexpr -Xcompiler -fopenmp \
               $(BOOST_CPPFLAGS) $(NETCDF_CPPFLAGS)
  LDFLAGS += -L$(CUDA_HOME)/lib64 -lcudart
  GPU_OBJ := $(BUILD_DIR)/models/level0_gpu.o
else
  GPU_OBJ :=
endif

# ==== Source Files ====
SRC := src/main.cpp \
       src/build_info.cpp \
       src/omp_info.cpp \
       src/model_setup.cpp \
       src/dependency_graph.cpp \
       src/partition.cpp \
       src/boundary_exchange.cpp \
       src/routing.cpp \
       src/end_info.cpp \
       src/sediment.cpp \
       src/models/hydraulics.cpp \
       src/models/grain_size.cpp \
       src/models/sediment_closures.cpp \
       src/models/mixed_store.cpp \
       src/I_O/node_info.cpp \
       src/I_O/output_series.cpp \
       src/I_O/inputs.cpp \
       src/I_O/config_loader.cpp \
       src/I_O/sediment_params.cpp \
       src/I_O/sediment_output.cpp \
       src/utils/time.cpp \
       src/utils/level_timing.cpp \
       src/utils/finite.cpp \
       src/utils/run_errors.cpp

# ==== Object files in build dir ====
OBJ := $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(SRC))
OBJ += $(GPU_OBJ)

# ==== Executable ====
BIN := $(BIN_DIR)/routing

# ==== Default Target ====
all: $(BIN)
	@echo "Build successful: $(BIN)"

# ==== Link executable ====
$(BIN): $(OBJ)
	@mkdir -p $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

# ==== Compile C++ source files ====
$(BUILD_DIR)/%.o: src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

# ==== Compile CUDA source file (only when USE_GPU=1) ====
ifeq ($(USE_GPU),1)
$(BUILD_DIR)/models/level0_gpu.o: src/models/level0_gpu.cu
	@mkdir -p $(dir $@)
	$(NVCC) $(NVCCFLAGS) -c $< -o $@
endif

# ==== Clean ====
clean:
	rm -rf $(BUILD_DIR) $(BIN_DIR)

# ==== Show detected build configuration ====
config:
	@echo "platform  : $(UNAME_S)"
	@echo "toolchain : $(TOOLCHAIN)"
	@echo "CXX       : $(CXX)  (origin: $(origin CXX))"
	@echo "CXXFLAGS  : $(CXXFLAGS)"
	@echo "CPPFLAGS  : $(CPPFLAGS)"
	@echo "LDFLAGS   : $(LDFLAGS)"
	@echo "USE_GPU   : $(USE_GPU)"

# ==== Sediment closure checks ====
# Built without -ffast-math, which would let the compiler assume no NaN or inf and drop
# the finiteness checks.
check-closures:
	@mkdir -p $(BIN_DIR)
	$(CXX) -O2 -std=c++17 $(BOOST_CPPFLAGS) -Isrc -o $(BIN_DIR)/check_sediment_closures tools/check_sediment_closures.cpp \
	    src/models/hydraulics.cpp src/models/grain_size.cpp src/models/sediment_closures.cpp
	./$(BIN_DIR)/check_sediment_closures

# ==== Mixed channel store checks ====
check-mixed-store:
	@mkdir -p $(BIN_DIR)
	$(CXX) -O2 -std=c++17 -Isrc -o $(BIN_DIR)/check_mixed_store tools/check_mixed_store.cpp \
	    src/models/mixed_store.cpp
	./$(BIN_DIR)/check_mixed_store

# ==== Finiteness test, under the production flags ====
# Built with the same CXXFLAGS as bin/routing, so it fails if those flags remove the NaN and
# inf test that the input checks rely on.
check-finite:
	@mkdir -p $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -Isrc -o $(BIN_DIR)/check_finite tools/check_finite.cpp src/utils/finite.cpp
	./$(BIN_DIR)/check_finite

.PHONY: all clean config check-closures check-mixed-store check-finite
