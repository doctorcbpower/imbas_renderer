#!/bin/bash -l
# =============================================================================
# Render a snapshot with imbas layers mode on Setonix.
#
# Build first, on a login node, from the imbas directory:
#     module load hdf5/1.14.5-parallel-api-v112
#     make clean && make SYSTEM=Setonix
#
# Dry run, 512^3 (the defaults below):
#     sbatch --export=ALL,SNAP=/path/to/snap_0125/snap_0125 tools/setonix_layers.slurm
#
# 2048^3: take a whole node and a thinner slab (see DEPTH below):
#     sbatch --cpus-per-task=128 --mem=230G --time=04:00:00 \
#            --export=ALL,SNAP=/path/to/snap_0125/snap_0125,DEPTH=5,SIZE=8192 \
#            tools/setonix_layers.slurm
#
# SNAP is the snapshot path without ".hdf5" (or ".0.hdf5" for a split one).
#
# A zoom on one object: add XC=..,YC=..,ZC=..,WIDTH=..,DEPTH=.. (same units as
# the snapshot; comoving Mpc for SWIFT).
# =============================================================================
#SBATCH --job-name=imbas
#SBATCH --account=pawsey1164
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=58880M
#SBATCH --time=00:30:00
#SBATCH --output=imbas-%j.out

# ---- what to render (override any of these with --export) --------------------
SNAP=${SNAP:?set SNAP to the snapshot path without .hdf5}
BOX=${BOX:-74.0631018}              # box side (L50 run: 50/h Mpc)

# Slab thickness.  The particles held in memory scale with it.  For a full-box
# view of 2048^3, DEPTH=5 needs about 1.0e9 particles (roughly 70-100 GB) and
# DEPTH=10 would exceed the limit of 2e9 particles per type.
DEPTH=${DEPTH:-10}

WIDTH=${WIDTH:-$BOX}                # image width and height
HALF=$(awk -v b="$BOX" 'BEGIN { printf "%.7f", b / 2 }')
XC=${XC:-$HALF}
YC=${YC:-$HALF}
ZC=${ZC:-$HALF}

SIZE=${SIZE:-4096}                  # grid cells per side; PNGs are half this
NGB=${NGB:-32}                      # neighbours for smoothing and dispersion
TYPES=${TYPES:--dark_matter}        # e.g. "-gas -dark_matter"

# Colour limits (log10 Msun/kpc^2 and log10 km/s), tuned on the 512^3 run
DENSITY_RANGE=${DENSITY_RANGE:-"6.6 8.55"}
COMPOSITE_RANGE=${COMPOSITE_RANGE:-"6.5 8.5"}
Q_RANGE=${Q_RANGE:-"1.2 2.3"}

# ---- where things are --------------------------------------------------------
IMBAS_DIR=${IMBAS_DIR:-$HOME/software/imbas_renderer}
OUT=${OUT:-$MYSCRATCH/imbas/$(basename "$SNAP")_${SLURM_JOB_ID:-manual}}
PYTHON=${PYTHON:-python3}           # needs numpy, h5py and matplotlib

module load hdf5/1.14.5-parallel-api-v112
# libpng built in the project software directory (see config/setonix.mk)
export LD_LIBRARY_PATH=/software/projects/pawsey1164/cpower/lib:${LD_LIBRARY_PATH:-}

set -eo pipefail

THREADS=${SLURM_CPUS_PER_TASK:-32}
export OMP_NUM_THREADS=$THREADS
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export HDF5_USE_FILE_LOCKING=FALSE
export PYTHONDONTWRITEBYTECODE=1

BIN=$IMBAS_DIR/imbas_renderer
[[ -x $BIN ]] || { echo "ERROR: $BIN not found: build imbas first" >&2; exit 1; }
[[ -f $SNAP.hdf5 || -f $SNAP.0.hdf5 ]] || { echo "ERROR: no snapshot at $SNAP" >&2; exit 1; }
mkdir -p "$OUT"

echo "snapshot : $SNAP"
echo "view     : centre ($XC, $YC, $ZC), width $WIDTH, depth $DEPTH, ${SIZE}x${SIZE}"
echo "output   : $OUT"
echo "threads  : $THREADS"

# GNU time reports the peak memory ("Maximum resident set size"), which is what
# to scale from when sizing the next job
TIMER=""
if /usr/bin/time -v true >/dev/null 2>&1; then TIMER="/usr/bin/time -v"; fi

# ---- grids: one task, many threads (layers mode does not use MPI) ------------
# $TYPES and $TIMER are deliberately unquoted so that they split into words
srun -N 1 -n 1 -c "$THREADS" $TIMER "$BIN" \
    -isHDF5 $TYPES -units 0 \
    -xc "$XC" -yc "$YC" -zc "$ZC" -lbox "$WIDTH" -depth "$DEPTH" \
    -image_size "$SIZE,$SIZE" -layer_ngb "$NGB" \
    -input "$SNAP" -layers "$OUT/grids.hdf5"

# ---- images ------------------------------------------------------------------
if ! "$PYTHON" -c "import numpy, h5py, matplotlib" >/dev/null 2>&1; then
    echo "NOTE: $PYTHON lacks numpy, h5py or matplotlib, so no PNGs were made."
    echo "      Colour $OUT/grids.hdf5 later with tools/colour_layers.py."
    exit 0
fi

# One pair of images per layer in the file (dm, gas, stars)
LAYERS=$("$PYTHON" -c "import h5py,sys; print(' '.join(h5py.File(sys.argv[1]).keys()))" "$OUT/grids.hdf5")
for layer in $LAYERS; do
    "$PYTHON" "$IMBAS_DIR/tools/colour_layers.py" "$OUT/grids.hdf5" --layer "$layer" \
        --supersample 2 --style density --density-range $DENSITY_RANGE \
        -o "$OUT/${layer}_density.png"
    "$PYTHON" "$IMBAS_DIR/tools/colour_layers.py" "$OUT/grids.hdf5" --layer "$layer" \
        --supersample 2 --style composite --density-range $COMPOSITE_RANGE \
        --q-range $Q_RANGE --gamma 1.1 -o "$OUT/${layer}_composite.png"
done

echo "done: $OUT"
ls -lh "$OUT"
