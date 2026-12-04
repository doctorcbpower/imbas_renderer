# Intel Mac with Homebrew in /usr/local

# make predefines CC=cc, which is Apple clang and lacks -fopenmp: default to
# Homebrew gcc.  CC from the command line or environment still wins.
ifeq ($(origin CC),default)
    CC := gcc-15
endif
# Homebrew's mpicc wraps Apple clang too
ifeq ($(ENABLE_MPI),1)
    export OMPI_CC ?= gcc-15
endif

PNG_INCL  := /usr/local/include
PNG_LIBS  := /usr/local/lib
PNG_OPTS  := -lpng

HDF5_INCL := /usr/local/include -DH5_USE_16_API
HDF5_LIBS := /usr/local/lib
HDF5_OPTS := -lhdf5 -lz

YAML_INCL := /usr/local/include
YAML_LIBS := /usr/local/lib
YAML_OPTS := -lyaml
