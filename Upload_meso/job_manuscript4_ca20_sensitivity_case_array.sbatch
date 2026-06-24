#!/bin/bash
#SBATCH --job-name=m4ca20sens_case
#SBATCH --time=03-00:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32GB
#SBATCH --output=slurm_m4ca20sens_%x_%A_%a.out
#SBATCH --error=slurm_m4ca20sens_%x_%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
ENV_DIR="$HOME/mamba_envs/rtm"
PHREEQC_ROOT="$HOME/local/phreeqc-3.8.6-17100"

: "${RST_SENS_KIND:?Set RST_SENS_KIND to rdt, np, or seg}"
: "${RST_CAMPAIGN_DATE:=20260624}"

RDT_GROUP="Manuscript4_dfn3_reaction_dt_sensitivity_ca20_dp1500_np1e7_n2_${RST_CAMPAIGN_DATE}"
NP_GROUP="Manuscript4_dfn3_particle_number_sensitivity_ca20_dp1500_rdt25_n2_${RST_CAMPAIGN_DATE}"
SEG_GROUP="Manuscript4_dfn3_segmentation_number_sensitivity_ca20_dp1500_np1e7_rdt25_${RST_CAMPAIGN_DATE}"

case "$RST_SENS_KIND" in
  rdt)
    VALUES=(10 25 50 100 500 1000 2000)
    VALUE="${VALUES[$SLURM_ARRAY_TASK_ID]}"
    GROUP="$RDT_GROUP"
    RUN_TAG="${GROUP}_rdt${VALUE}s"
    NB_PART=10000000
    REACTION_DT="$VALUE"
    SEGMENTATION_N=2
    ;;
  np)
    VALUES=(100000 1000000 10000000 20000000)
    VALUE="${VALUES[$SLURM_ARRAY_TASK_ID]}"
    GROUP="$NP_GROUP"
    if [[ "$VALUE" == "100000" ]]; then LABEL=np1e5
    elif [[ "$VALUE" == "1000000" ]]; then LABEL=np1e6
    elif [[ "$VALUE" == "10000000" ]]; then LABEL=np1e7
    elif [[ "$VALUE" == "20000000" ]]; then LABEL=np2e7
    else LABEL="np${VALUE}"; fi
    RUN_TAG="${GROUP}_${LABEL}"
    NB_PART="$VALUE"
    REACTION_DT=25
    SEGMENTATION_N=2
    ;;
  seg)
    VALUES=(1 2 3 4)
    VALUE="${VALUES[$SLURM_ARRAY_TASK_ID]}"
    GROUP="$SEG_GROUP"
    RUN_TAG="${GROUP}_n${VALUE}"
    NB_PART=10000000
    REACTION_DT=25
    SEGMENTATION_N="$VALUE"
    ;;
  *)
    echo "Unknown RST_SENS_KIND=${RST_SENS_KIND}" >&2
    exit 2
    ;;
esac

WORK_PARENT="${SLURM_TMPDIR:-/tmp/${USER}}"
WORKDIR="${WORK_PARENT}/m4ca20sens_${RST_SENS_KIND}_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"

cleanup() {
  rm -rf "$WORKDIR"
}
trap cleanup EXIT

echo "[start] $(date --iso-8601=seconds)"
echo "[case] kind=${RST_SENS_KIND} value=${VALUE} run_tag=${RUN_TAG}"
echo "[settings] np=${NB_PART} rdt=${REACTION_DT} n=${SEGMENTATION_N}"
echo "[host] $(hostname)"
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
RST_CASES=p16_a2p5 \
RST_PRESSURE_DROP_PA=1500 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=20 \
RST_S6_MMOL_PER_KGW=20 \
RST_NB_PART="$NB_PART" \
RST_BTC_NB_PART=1000000 \
RST_REACTION_DT="$REACTION_DT" \
RST_SEGMENTATION_N="$SEGMENTATION_N" \
RST_SKIP_INITIAL_BTC=1 \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_PHREEQC_ROOT="$PHREEQC_ROOT" \
RST_PHREEQC_EXE="$PHREEQC_ROOT/bin/phreeqc" \
RST_PHREEQC_DB="$PHREEQC_ROOT/database/phreeqc.dat" \
RST_BTC_T_MAX=1e8 \
RST_BTC_T_TOTAL=1e8 \
RST_BTC_REACTION_DT=1e8 \
RST_BTC_NT=200 \
RST_BTC_OUTPUT_INTERVAL=1e7 \
RST_BTC_INJECTION_TIME=0 \
"$ENV_DIR/bin/python" scripts/run_manuscript_single_particle_segmentation.py

mkdir -p "$ROOT/Output"
rsync -a "Output/${RUN_TAG}" "$ROOT/Output/"

echo "[done] $(date --iso-8601=seconds)"
