#!/bin/bash
# One render (a single image, rotation or zoom), on one node with OpenMP.
# For an MPI build (build.sh ENABLE_MPI=1) add e.g.
#   --ntasks=4 --cpus-per-task=32 --mem=230G
#   sbatch --account=<project> scripts/setonix/render_image.sbatch my.yml [options]
# Submit from the repository root, or set IMBAS_DIR.
#SBATCH --job-name=imbas
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=58G
#SBATCH --time=01:00:00
#SBATCH --output=imbas_%j.out
set -euo pipefail
IMBAS_DIR="${IMBAS_DIR:-$SLURM_SUBMIT_DIR}"
source "$IMBAS_DIR/scripts/setonix/env.sh"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close

CONFIG="${1:?usage: render_image.sbatch config.yml [options]}"
shift
srun -n "$SLURM_NTASKS" -c "$SLURM_CPUS_PER_TASK" "$IMBAS_DIR/imbas_renderer" -config "$CONFIG" "$@"
