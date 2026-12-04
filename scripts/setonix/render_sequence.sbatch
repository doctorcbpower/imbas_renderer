#!/bin/bash
# Interpolated snapshot sequence.  As a job array each task renders one interval.
#   sbatch ... render_sequence.sbatch base.yml snapshots.txt outdir --probe-only
#   sbatch ... --array=0-<K-1> render_sequence.sbatch base.yml snapshots.txt outdir
# Further arguments go to tools/render_sequence.sh (--nframes, --mode, ...);
# give the probe and the array the same ones.  Without --array it renders all.
#SBATCH --job-name=imbas_seq
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=58G
#SBATCH --time=04:00:00
#SBATCH --output=imbas_%A_%a.out
set -euo pipefail
IMBAS_DIR="${IMBAS_DIR:-$SLURM_SUBMIT_DIR}"
source "$IMBAS_DIR/scripts/setonix/env.sh"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export IMBAS_LAUNCHER="srun -n 1 -c $SLURM_CPUS_PER_TASK"

CONFIG="${1:?usage: render_sequence.sbatch config.yml snapshots.txt outdir [options]}"
LIST="${2:?missing snapshot list}"
OUTDIR="${3:?missing output directory}"
shift 3
INTERVAL=()
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] && INTERVAL=(--interval "$SLURM_ARRAY_TASK_ID")

"$IMBAS_DIR/tools/render_sequence.sh" -b "$IMBAS_DIR/imbas_renderer" \
    -c "$CONFIG" -o "$OUTDIR" ${INTERVAL[@]+"${INTERVAL[@]}"} "$@" "$LIST"
