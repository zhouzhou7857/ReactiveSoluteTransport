#!/bin/bash
#SBATCH --job-name=m3_btc25
#SBATCH --time=01-00:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=96GB
#SBATCH --array=0-17%1
#SBATCH --output=slurm_m3_btc25_%A_%a.out
#SBATCH --error=slurm_m3_btc25_%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

cd /storage/simple/users/zhouw/work_reactive_transport_dfn

ENV_DIR="$HOME/mamba_envs/rtm"

export PATH="$ENV_DIR/bin:$PATH"
export LD_LIBRARY_PATH="$ENV_DIR/lib:${LD_LIBRARY_PATH:-}"
export CPATH="$ENV_DIR/include:$ENV_DIR/include/suitesparse:${CPATH:-}"
export LIBRARY_PATH="$ENV_DIR/lib:${LIBRARY_PATH:-}"

export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMEXPR_NUM_THREADS="$SLURM_CPUS_PER_TASK"

RUNS=(
  "Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp500_np1e6_rdt25_n2_20260614_fixed"
  "Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp1500_np1e6_rdt25_n2_20260614_fixed"
  "Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp3000_np1e6_rdt25_n2_20260614_fixed"
)
CASES=(p9_a1p5 p12_a2p0 p16_a2p5)
LABELS=(initial final)

run_index=$((SLURM_ARRAY_TASK_ID / 6))
case_index=$(((SLURM_ARRAY_TASK_ID / 2) % 3))
label_index=$((SLURM_ARRAY_TASK_ID % 2))

RUN_ROOT="${RUNS[$run_index]}"
CASE_NAME="${CASES[$case_index]}"
LABEL_NAME="${LABELS[$label_index]}"

echo "[start] $(date --iso-8601=seconds)"
echo "[run] $RUN_ROOT"
echo "[case] $CASE_NAME"
echo "[label] $LABEL_NAME"

export RST_BTC_CASES="$CASE_NAME"
export RST_BTC_LABELS="$LABEL_NAME"
export RST_BTC_NB_PART=1000000
export RST_BTC_T_TOTAL=1e7
export RST_BTC_NT=250
export RST_BTC_INJECTION_TIME=0
export RST_BTC_OUTPUT_INTERVAL=1e6
export RST_BTC_REACTION_DT=25
export RST_FRACTURE_THICKNESS=1.0

"$ENV_DIR/bin/python" scripts/rerun_existing_btc_cases.py "$RUN_ROOT"

echo "[done] $(date --iso-8601=seconds)"
