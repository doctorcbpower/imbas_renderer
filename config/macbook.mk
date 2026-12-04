# Apple Silicon Mac with Homebrew in /opt/homebrew
export MACOSX_DEPLOYMENT_TARGET := 26.4

# make predefines CC=cc, which is Apple clang and lacks -fopenmp: default to
# Homebrew gcc.  CC from the command line or environment still wins.
ifeq ($(origin CC),default)
    CC := gcc-15
endif
# Homebrew's mpicc wraps Apple clang too
ifeq ($(ENABLE_MPI),1)
    export OMPI_CC ?= gcc-15
endif

PNG_INCL  := /opt/homebrew/include
PNG_LIBS  := /opt/homebrew/lib
PNG_OPTS  := -lpng

HDF5_INCL := /opt/homebrew/include -DH5_USE_16_API
HDF5_LIBS := /opt/homebrew/lib
HDF5_OPTS := -lhdf5 -lz

YAML_INCL := /opt/homebrew/include
YAML_LIBS := /opt/homebrew/lib
YAML_OPTS := -lyaml
