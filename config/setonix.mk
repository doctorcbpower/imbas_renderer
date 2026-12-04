# Setonix (Pawsey).  Load an HDF5 module first so that HDF5_DIR is set.
# The compiler is make's default, cc.  MPI builds use mpicc; to use another
# wrapper set, for example, MPICC := cc here.

PNG_HOME  := /software/projects/pawsey1164/cpower
PNG_INCL  := $(PNG_HOME)/include
PNG_LIBS  := $(PNG_HOME)/lib
PNG_OPTS  := -lpng

HDF5_INCL := $(HDF5_DIR)/include -DH5_USE_16_API
HDF5_LIBS := $(HDF5_DIR)/lib
HDF5_OPTS := -lhdf5

# libyaml is needed to link.  If it is not on the compiler's default search
# path, also set YAML_INCL and YAML_LIBS.
YAML_OPTS := -lyaml

# The cc wrapper asks pkg-config for xpmem.  Loading hdf5 puts a Spack pkgconf
# first on PATH, which does not search the system directories, so every compile
# fails with "Package xpmem was not found".  Add the directory holding
# xpmem.pc, after the module directories so that those still take precedence.
export PKG_CONFIG_PATH := $(PKG_CONFIG_PATH):/usr/lib64/pkgconfig
