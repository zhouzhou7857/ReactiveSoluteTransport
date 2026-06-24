#!/bin/bash
#SBATCH --job-name=m4ca20_press
#SBATCH --time=03-00:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=96GB
#SBATCH --output=slurm_m4ca20_pressure_%x_%A_%a.out
#SBATCH --error=slurm_m4ca20_pressure_%x_%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
ENV_DIR="$HOME/mamba_envs/rtm"
PHREEQC_ROOT="$HOME/local/phreeqc-3.8.6-17100"

: "${RST_CAMPAIGN_LABEL:?Set RST_CAMPAIGN_LABEL, e.g. np1e6_rdt25_n4}"
: "${RST_NB_PART_VALUE:?Set RST_NB_PART_VALUE}"
: "${RST_REACTION_DT_VALUE:?Set RST_REACTION_DT_VALUE}"
: "${RST_SEGMENTATION_N_VALUE:=4}"
: "${RST_BTC_NB_PART_VALUE:=1000000}"
: "${RST_BTC_T_MAX_VALUE:=1e8}"
: "${RST_BTC_REACTION_DT_VALUE:=1e8}"
: "${RST_BTC_NT_VALUE:=200}"
: "${RST_CAMPAIGN_DATE:=20260622}"

PRESSURES=(500 1500 3000)
PRESSURE="${PRESSURES[$SLURM_ARRAY_TASK_ID]}"
RUN_TAG="Manuscript4_random_inlet_dfn_flow_aperture_btc_ca20_dp${PRESSURE}_${RST_CAMPAIGN_LABEL}_${RST_CAMPAIGN_DATE}_server"

WORK_PARENT="${SLURM_TMPDIR:-/tmp/${USER}}"
WORKDIR="${WORK_PARENT}/m4ca20_pressure_${RST_CAMPAIGN_LABEL}_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"

cleanup() {
  rm -rf "$WORKDIR"
}
trap cleanup EXIT

echo "[start] $(date --iso-8601=seconds)"
echo "[case] campaign=${RST_CAMPAIGN_LABEL} pressure=${PRESSURE} Pa run_tag=${RUN_TAG}"
echo "[host] $(hostname)"
echo "[root] ${ROOT}"
echo "[workdir] ${WORKDIR}"

test -x "$ROOT/Code/Release/ReactiveTransportPart"
test -x "$PHREEQC_ROOT/bin/phreeqc"
test -f "$PHREEQC_ROOT/database/phreeqc.dat"

mkdir -p "$WORKDIR/Code/Release" "$WORKDIR/Code/src" "$WORKDIR/Output"
rsync -a "$ROOT/scripts/" "$WORKDIR/scripts/"
rsync -a "$ROOT/Input/" "$WORKDIR/Input/"
rsync -a "$ROOT/Code/src/" "$WORKDIR/Code/src/"
cp "$ROOT/Code/Release/ReactiveTransportPart" "$WORKDIR/Code/Release/ReactiveTransportPart"

cd "$WORKDIR"

export PATH="$ENV_DIR/bin:$PATH"
export LD_LIBRARY_PATH="$ENV_DIR/lib:${LD_LIBRARY_PATH:-}"
export CPATH="$ENV_DIR/include:$ENV_DIR/include/suitesparse:${CPATH:-}"
export LIBRARY_PATH="$ENV_DIR/lib:${LIBRARY_PATH:-}"

export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMEXPR_NUM_THREADS="$SLURM_CPUS_PER_TASK"

export RST_RECORD_PARTICLE_POSITIONS=0
export RST_RECORD_INITIAL_PARTICLE_POSITIONS=0
export RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS=0
export RST_RECORD_PARTICLE_HISTORIES=0
export RST_USE_PROJECTION_CACHE=0
export RST_RECORD_SEGMENT_TIMES=0
export RST_RTM_STORE_ARRIVAL_TIMES=0
export RST_ACTIVE_ONLY_PARTICLES=1
export RST_ACTIVE_PARTICLE_COMPACT_INTERVAL=100
export RST_STRICT_TOPO_BACKBONE=1

RST_RUN_TAG="$RUN_TAG" \
RST_CASES=p9_a1p5,p12_a2p0,p16_a2p5 \
RST_PRESSURE_DROP_PA="$PRESSURE" \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=20 \
RST_S6_MMOL_PER_KGW=20 \
RST_NB_PART="$RST_NB_PART_VALUE" \
RST_BTC_NB_PART="$RST_BTC_NB_PART_VALUE" \
RST_REACTION_DT="$RST_REACTION_DT_VALUE" \
RST_SEGMENTATION_N="$RST_SEGMENTATION_N_VALUE" \
RST_SKIP_INITIAL_BTC=0 \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_PHREEQC_ROOT="$PHREEQC_ROOT" \
RST_PHREEQC_EXE="$PHREEQC_ROOT/bin/phreeqc" \
RST_PHREEQC_DB="$PHREEQC_ROOT/database/phreeqc.dat" \
RST_BTC_T_MAX="$RST_BTC_T_MAX_VALUE" \
RST_BTC_REACTION_DT="$RST_BTC_REACTION_DT_VALUE" \
RST_BTC_NT="$RST_BTC_NT_VALUE" \
"$ENV_DIR/bin/python" scripts/run_manuscript_single_particle_segmentation.py

mkdir -p "$ROOT/Output"
rsync -a "Output/${RUN_TAG}" "$ROOT/Output/"

echo "[done] $(date --iso-8601=seconds)"
