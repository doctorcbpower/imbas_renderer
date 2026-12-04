# Setonix (Pawsey).  Load an HDF5 module first (scripts/setonix/env.sh).
# Override the library locations on the command line or in the environment,
# e.g. make SYSTEM=Setonix PNG_HOME=/path/to/libpng
PNG_HOME  ?= $(MYSOFTWARE)
YAML_HOME ?= $(PNG_HOME)
HDF5_HOME ?= $(or $(PAWSEY_HDF5_HOME),$(HDF5_DIR))

# There is no mpicc: the Cray cc wrapper already links MPI
MPICC := cc

PNG_INCL  := $(PNG_HOME)/include
PNG_LIBS  := $(PNG_HOME)/lib
PNG_OPTS  := -lpng

HDF5_INCL := $(HDF5_HOME)/include -DH5_USE_16_API
HDF5_LIBS := $(HDF5_HOME)/lib
HDF5_OPTS := -lhdf5

YAML_INCL := $(YAML_HOME)/include
YAML_LIBS := $(YAML_HOME)/lib
YAML_OPTS := -lyaml

# These prefixes may also hold another mpi.h (e.g. Open MPI), which must not
# shadow the compiler wrapper's: search them last
LIB_I := -idirafter

# so that the binary finds these libraries inside batch jobs
LDFLAGS += -Wl,-rpath,$(PNG_LIBS) -Wl,-rpath,$(YAML_LIBS) -Wl,-rpath,$(HDF5_LIBS)

# The cc wrapper asks pkg-config for xpmem.  Loading hdf5 puts a Spack pkgconf
# first on PATH, which does not search the system directories, so every compile
# fails with "Package xpmem was not found".  Add the directory holding
# xpmem.pc, after the module directories so that those still take precedence.
export PKG_CONFIG_PATH := $(PKG_CONFIG_PATH):/usr/lib64/pkgconfig
