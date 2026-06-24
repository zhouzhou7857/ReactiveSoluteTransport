#!/bin/bash
#SBATCH --job-name=m3_rdt25n4_post
#SBATCH --time=04:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --output=slurm_m3_rdt25n4_post_%j.out
#SBATCH --error=slurm_m3_rdt25n4_post_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

cd /storage/simple/users/zhouw/work_reactive_transport_dfn

ENV_DIR="$HOME/mamba_envs/rtm"

export PATH="$ENV_DIR/bin:$PATH"
export LD_LIBRARY_PATH="$ENV_DIR/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMEXPR_NUM_THREADS="$SLURM_CPUS_PER_TASK"

"$ENV_DIR/bin/python" scripts/postprocess_manuscript3_np1e6_rdt25_n4.py

echo "[done] $(date --iso-8601=seconds)"
