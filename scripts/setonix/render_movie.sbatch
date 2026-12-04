#!/bin/bash -l
# =============================================================================
# Make a layers-mode movie (rotation with zoom) of one snapshot on Setonix.
#
# Build first (scripts/setonix/build.sh), and set VENV to a virtual environment
# with numpy, h5py and matplotlib.  Submit from anywhere, giving IMBAS_DIR if
# that is not the repository root.  Settings are environment variables:
#
# 1. Key frames: writes grid files to tune colours with tools/tune_colours.ipynb
#     MODE=keyframes SNAP=/path/to/snap_0125 XC=.. YC=.. ZC=.. \
#         sbatch --account=<project> --export=ALL scripts/setonix/render_movie.sbatch
#
# 2. The movie, with the limits chosen in the notebook:
#     MODE=movie DENSITY_RANGE="6.6 8.5" Q_RANGE="1.2 2.3" SNAP=... XC=.. YC=.. ZC=.. \
#         sbatch --account=<project> --export=ALL scripts/setonix/render_movie.sbatch
#
# Resubmit with the same OUT to resume: finished frames are skipped.  Use a new
# OUT after changing the view or the colours.
#
# The camera sees a sphere enclosing the widest view, so memory grows quickly
# with WIDTH.  For wide views of 2048^3 add --cpus-per-task=128 --mem=230G.
# =============================================================================
#SBATCH --job-name=imbas_movie
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=58880M
#SBATCH --time=04:00:00
#SBATCH --output=imbas_movie_%j.out

# ---- what to render ----------------------------------------------------------
MODE=${MODE:-keyframes}             # keyframes or movie
SNAP=${SNAP:?set SNAP to the snapshot path without .hdf5}
XC=${XC:?set XC, YC, ZC to the centre of the movie}
YC=${YC:?set YC}
ZC=${ZC:?set ZC}
WIDTH=${WIDTH:-10}                  # widest image width (snapshot units)
WIDTH_MIN=${WIDTH_MIN:-3}           # width at closest approach
FRAMES=${FRAMES:-600}               # 20 s at 30 frames/s
TURNS=${TURNS:-1}
TILT=${TILT:-20}
SIZE=${SIZE:-"1920,1080"}           # size of the movie; grids are SUPERSAMPLE x
SUPERSAMPLE=${SUPERSAMPLE:-2}
NGB=${NGB:-32}                      # smoothing neighbours (fewer: sharper)
TYPES=${TYPES:--dark_matter}
LAYER=${LAYER:-dm}                  # layer to colour: dm, gas or stars

# ---- colours (log10 Msun/kpc^2 and log10 km/s) -------------------------------
STYLES=${STYLES:-"density composite"}
DENSITY_RANGE=${DENSITY_RANGE:-"6.5 8.5"}
Q_RANGE=${Q_RANGE:-"1.2 2.3"}
GAMMA=${GAMMA:-1.1}

# ---- running -----------------------------------------------------------------
# Each chunk reads the whole snapshot again, so keep chunks large; a chunk's
# grids stay on disk until it has been coloured
CHUNK=${CHUNK:-150}
JOBS=${JOBS:-8}                     # frames coloured at once
IMBAS_DIR=${IMBAS_DIR:-$SLURM_SUBMIT_DIR}
OUT=${OUT:-$MYSCRATCH/imbas/movie_$(basename "$SNAP")_${SLURM_JOB_ID:-manual}}

source "$IMBAS_DIR/scripts/setonix/env.sh"
[[ -n ${VENV:-} ]] && source "$VENV/bin/activate"
set -eo pipefail

THREADS=${SLURM_CPUS_PER_TASK:-32}
export OMP_NUM_THREADS=$THREADS OMP_PLACES=cores OMP_PROC_BIND=close
export HDF5_USE_FILE_LOCKING=FALSE PYTHONDONTWRITEBYTECODE=1

BIN=$IMBAS_DIR/imbas_renderer
[[ -x $BIN ]] || { echo "ERROR: $BIN not found: run scripts/setonix/build.sh" >&2; exit 1; }
[[ -f $SNAP.hdf5 || -f $SNAP.0.hdf5 ]] || { echo "ERROR: no snapshot at $SNAP" >&2; exit 1; }
[[ $MODE == keyframes || $MODE == movie ]] || { echo "ERROR: MODE is keyframes or movie" >&2; exit 1; }
python3 -c "import numpy, h5py, matplotlib" ||
    { echo "ERROR: python3 lacks numpy, h5py or matplotlib: set VENV" >&2; exit 1; }
mkdir -p "$OUT"

python3 "$IMBAS_DIR/tools/make_camera.py" --frames "$FRAMES" --width "$WIDTH" \
    --width-min "$WIDTH_MIN" --turns "$TURNS" --tilt "$TILT" > "$OUT/camera.txt"

# the grids are SUPERSAMPLE times the movie size
GRID=$(awk -F, -v s="$SUPERSAMPLE" '{ printf "%d,%d", $1 * s, $2 * s }' <<< "$SIZE")
# $TYPES is unquoted on purpose, to split into words
RENDER_ARGS=(-isHDF5 $TYPES -units 0 -xc "$XC" -yc "$YC" -zc "$ZC"
             -image_size "$GRID" -layer_ngb "$NGB" -input "$SNAP")
RUN=(srun -N 1 -n 1 -c "$THREADS")

echo "mode $MODE: centre ($XC, $YC, $ZC), width $WIDTH to $WIDTH_MIN, $FRAMES frames"
echo "output: $OUT"

if [[ $MODE == keyframes ]]; then
    # widest, intermediate and closest views, from one load of the snapshot.
    # The widest is included, so the sphere matches that of the movie.
    awk -v a=0 -v b=$((FRAMES / 4)) -v c=$((FRAMES / 2)) \
        '!/^#/ && ($1 == a || $1 == b || $1 == c)' "$OUT/camera.txt" > "$OUT/keyframes.txt"
    "${RUN[@]}" "$BIN" "${RENDER_ARGS[@]}" -camera "$OUT/keyframes.txt" \
        -layers "$OUT/key.hdf5"
    echo "done.  Copy $OUT/key.*.hdf5 home and open tools/tune_colours.ipynb"
else
    MOVIE=()
    command -v ffmpeg >/dev/null || MOVIE=(--no-movie)
    # the whole of render_flight.py runs on the allocated cores
    "${RUN[@]}" python3 "$IMBAS_DIR/tools/render_flight.py" \
        --renderer "$BIN" --camera "$OUT/camera.txt" --outdir "$OUT" \
        --name movie --layer "$LAYER" --styles $STYLES \
        --density-range $DENSITY_RANGE --q-range $Q_RANGE --gamma "$GAMMA" \
        --supersample "$SUPERSAMPLE" --chunk "$CHUNK" --jobs "$JOBS" \
        ${MOVIE[@]+"${MOVIE[@]}"} -- "${RENDER_ARGS[@]}"
    if [[ ${#MOVIE[@]} -gt 0 ]]; then
        echo "No ffmpeg here.  Copy a frame directory home and encode it with:"
        echo "  ffmpeg -framerate 30 -i frame.%04d.png -c:v libx264 -preset slow -crf 17 -pix_fmt yuv420p movie.mp4"
    fi
    echo "done: $OUT"
fi
