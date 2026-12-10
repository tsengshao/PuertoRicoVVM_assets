#!/bin/bash
#SBATCH --job-name=rll-soil
#SBATCH --cpus-per-task=5
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=outputs/global/soil-%j.log

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PROJ_NETWORK=OFF
exec /home/C.shaoyu/miniforge3/envs/gdal/bin/python -u global_soil.py "${1:-fetch}" --config "${2:-configs/global_soil.json}"
