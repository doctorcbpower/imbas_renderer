# ==============================
# Imbas_renderer Makefile
# Clean, modular, feature-driven
# ==============================

# -------- User options --------
# Optional external configuration (overrides defaults)
# Usage: make CONFIG=Config.mk or provide a custom file
CONFIG ?= Config.mk
-include $(CONFIG)

# Precedence: Makefile defaults < Config.mk < command line

SYSTEM ?= MacBook
ENABLE_OPENMP ?= 1
ENABLE_MPI    ?= 0

# -------- Target binary --------
BIN := imbas_renderer

# -------- Base flags --------
CFLAGS  := -Wall -Wextra -O3 -ffast-math -std=gnu17
LDFLAGS :=
LDLIBS  := -lm

# -------- Machine settings --------
# One file per machine in config/, chosen by SYSTEM (case is ignored).  It sets
# the library paths and may change CC, MPICC, CFLAGS, LDFLAGS or LDLIBS.  To
# add a machine, copy one of the files and build with SYSTEM=<its name>.
CONFIG_DIR   ?= config
MACHINE_FILE := $(CONFIG_DIR)/$(shell echo '$(SYSTEM)' | tr '[:upper:]' '[:lower:]').mk
ifeq ($(wildcard $(MACHINE_FILE)),)
    $(error No machine file '$(MACHINE_FILE)' for SYSTEM=$(SYSTEM). Available: $(basename $(notdir $(wildcard $(CONFIG_DIR)/*.mk))))
endif
MPICC := mpicc
# how the libpng and libyaml include directories are searched
LIB_I := -I
include $(MACHINE_FILE)

# -------- Feature flags (OPT passed into code) --------

# -------- OpenMP --------
ifeq ($(ENABLE_OPENMP),1)
    OPT += -DENABLE_OPENMP

    ifeq ($(findstring clang,$(CC)),clang)
        CFLAGS  += -Xpreprocessor -fopenmp
        LDLIBS  += -lomp
    else
        CFLAGS  += -fopenmp
        LDFLAGS += -fopenmp
    endif
endif

# -------- MPI --------
ifeq ($(ENABLE_MPI),1)
    CC := $(MPICC)
    OPT += -DENABLE_MPI
endif

# -------- Hybrid MPI + OpenMP notes --------
# If both ENABLE_MPI=1 and ENABLE_OPENMP=1:
# - Uses mpicc as compiler
# - Still applies OpenMP flags (-fopenmp or clang equivalent)
# This enables hybrid parallelism (MPI between nodes, OpenMP within node)

# ---------------------------------------------------------------------------
# Include paths
# ---------------------------------------------------------------------------
INCL := \
    -Isrc/core   \
    -Isrc/io     \
    -Isrc/tree   \
    -Isrc/sph    \
    -Isrc/render \
    -Isrc/layers \
    -Isrc/parallel

ALL_INCL := $(INCL) \
    -I$(HDF5_INCL) \
    $(LIB_I)$(PNG_INCL) \
    $(if $(YAML_INCL),$(LIB_I)$(YAML_INCL))

# ---------------------------------------------------------------------------
# Sources, objects, deps  (auto-discovered)
# ---------------------------------------------------------------------------
SRC_DIR   := src
BUILD_DIR := build

SRCS := $(shell find $(SRC_DIR) -name '*.c')
OBJS := $(patsubst $(SRC_DIR)/%.c, $(BUILD_DIR)/%.o, $(SRCS))
CFLAGS += $(OPT)
DEPS := $(OBJS:.o=.d)

# -------- Build rules --------
all: $(BIN)

$(BIN): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $^ \
	    -L$(HDF5_LIBS) $(HDF5_OPTS) \
	    -L$(PNG_LIBS)  $(PNG_OPTS)  \
	    $(if $(YAML_LIBS),-L$(YAML_LIBS)) $(YAML_OPTS) \
	    $(LDLIBS)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(ALL_INCL) -MMD -MP -c $< -o $@

# -------- Dependency include --------
# Must follow the first rule, or a dependency file supplies the default goal
-include $(DEPS)

# -------- Utilities --------
clean:
	rm -rf $(BUILD_DIR) $(BIN)

print-config:
	@echo "SYSTEM        = $(SYSTEM)"
	@echo "MACHINE_FILE  = $(MACHINE_FILE)"
	@echo "CC            = $(CC)"
	@echo "ENABLE_OPENMP = $(ENABLE_OPENMP)"
	@echo "ENABLE_MPI    = $(ENABLE_MPI)"
	@echo "CFLAGS        = $(CFLAGS)"
	@echo "LDFLAGS       = $(LDFLAGS)"
	@echo "LDLIBS        = $(LDLIBS)"

.PHONY: all clean print-config
