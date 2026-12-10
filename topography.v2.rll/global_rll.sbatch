#!/bin/bash
#SBATCH --job-name=rll-global
#SBATCH --cpus-per-task=5
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=outputs/global/slurm-%j.log

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PROJ_NETWORK=OFF
stage="${1:-fetch}"
verify=()
if [[ "$stage" == build ]]; then
    verify=(--verify-grads)
fi
exec /home/C.shaoyu/miniforge3/envs/gdal/bin/python -u global_rll.py "$stage" --config "${2:-configs/global.json}" "${verify[@]}"
