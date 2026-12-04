# =============================================================================
# imbas_renderer — Config.mk
# =============================================================================

# Keep comments on their own lines: make includes any whitespace before an
# inline comment in the value, which silently breaks the 1/0 tests.
# OpenMP on? 1 yes, 0 no
ENABLE_OPENMP ?= 1
# MPI on? 1 yes, 0 no
ENABLE_MPI    ?= 0

# Include CIC
OPT += -DCIC
OPT += -DCIC_STRIP_HEIGHT=64
OPT += -DMAX_H_DEPOSIT_PX=8
OPT += -DMIN_RHO_FRAC=0.1
OPT += -DIMAGE_DIMENSIONX=1024
OPT += -DIMAGE_DIMENSIONY=1024
#OPT += -DMAX_H_VOXELS=8
#OPT += -DLONG_IDS
#OPT += -DVELOCITIES
#OPT += -DIMAGE
#OPT += -DDEBUG
#OPT += -DSCATTER_DECOMPOSITION
#OPT += -DNONPERIODIC
#OPT += -DKERNEL_SMOOTHING
#OPT += -DSMOOTH_GRID=512

# ---------------------------------------------------------------------------
# Target system  (uncomment exactly one, or add config/<name>.mk and name it)
# ---------------------------------------------------------------------------
SYSTEM ?= MacBook
#SYSTEM ?= MacPro
#SYSTEM ?= OzSTAR
#SYSTEM ?= Setonix

