# OzSTAR (Swinburne).  Load an HDF5 module first so that EBROOTHDF5 is set.
# Override the library locations on the command line or in the environment.
PNG_HOME  ?= /opt/local
YAML_HOME ?= $(or $(EBROOTLIBYAML),/usr)
HDF5_HOME ?= $(EBROOTHDF5)

PNG_INCL  := $(PNG_HOME)/include
PNG_LIBS  := $(PNG_HOME)/lib
PNG_OPTS  := -lpng

HDF5_INCL := $(HDF5_HOME)/include -DH5_USE_16_API
HDF5_LIBS := $(HDF5_HOME)/lib
HDF5_OPTS := -lhdf5

YAML_INCL := $(YAML_HOME)/include
YAML_LIBS := $(YAML_HOME)/lib
YAML_OPTS := -lyaml

# These prefixes may also hold another mpi.h: search them last
LIB_I := -idirafter

# so that the binary finds these libraries inside batch jobs
LDFLAGS += -Wl,-rpath,$(PNG_LIBS) -Wl,-rpath,$(YAML_LIBS) -Wl,-rpath,$(HDF5_LIBS)
