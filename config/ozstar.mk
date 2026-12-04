# OzSTAR (Swinburne).  Load an HDF5 module first so that EBROOTHDF5 is set.

PNG_INCL  := /opt/local/include
PNG_LIBS  := /opt/local/lib
PNG_OPTS  := -lpng

HDF5_INCL := $(EBROOTHDF5)/include -DH5_USE_16_API
HDF5_LIBS := $(EBROOTHDF5)/lib
HDF5_OPTS := -lhdf5

# libyaml is needed to link.  If it is not on the compiler's default search
# path, also set YAML_INCL and YAML_LIBS.
YAML_OPTS := -lyaml
