#!/bin/bash
# Layers-mode camera path.  Resubmit to resume: finished frames are skipped.
#   sbatch ... --export=ALL,VENV=/path/to/venv render_flight.sbatch \
#       camera.txt outdir [render_flight.py options] -- <renderer arguments>
# VENV must provide numpy, h5py and matplotlib.  Without ffmpeg on the PATH the
# frames are written and the movie can be encoded elsewhere.
#SBATCH --job-name=imbas_flight
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=58G
#SBATCH --time=04:00:00
#SBATCH --output=imbas_flight_%j.out
set -euo pipefail
IMBAS_DIR="${IMBAS_DIR:-$SLURM_SUBMIT_DIR}"
source "$IMBAS_DIR/scripts/setonix/env.sh"
[ -n "${VENV:-}" ] && source "$VENV/bin/activate"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

CAMERA="${1:?usage: render_flight.sbatch camera.txt outdir [options] -- args}"
OUTDIR="${2:?missing output directory}"
shift 2
MOVIE=()
command -v ffmpeg >/dev/null || MOVIE=(--no-movie)

srun -n 1 -c "$SLURM_CPUS_PER_TASK" python3 "$IMBAS_DIR/tools/render_flight.py" \
    --renderer "$IMBAS_DIR/imbas_renderer" --camera "$CAMERA" --outdir "$OUTDIR" \
    --jobs 8 ${MOVIE[@]+"${MOVIE[@]}"} "$@"
