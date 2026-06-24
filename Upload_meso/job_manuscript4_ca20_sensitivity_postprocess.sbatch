#!/bin/bash
#SBATCH --job-name=m4ca20sens_post
#SBATCH --time=02:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --output=slurm_m4ca20sens_post_%j.out
#SBATCH --error=slurm_m4ca20sens_post_%j.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
ENV_DIR="$HOME/mamba_envs/rtm"

: "${RST_CAMPAIGN_DATE:=20260624}"

cd "$ROOT"
export PATH="$ENV_DIR/bin:$PATH"
export LD_LIBRARY_PATH="$ENV_DIR/lib:${LD_LIBRARY_PATH:-}"

echo "[postprocess start] $(date --iso-8601=seconds)"
echo "[date tag] ${RST_CAMPAIGN_DATE}"
"$ENV_DIR/bin/python" scripts/postprocess_manuscript4_dfn3_sensitivity_ca20.py
echo "[postprocess done] $(date --iso-8601=seconds)"
