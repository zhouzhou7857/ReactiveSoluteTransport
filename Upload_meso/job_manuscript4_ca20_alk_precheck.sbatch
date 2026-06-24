#!/bin/bash
#SBATCH --job-name=m4ca20_alk_pre
#SBATCH --time=04:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32GB
#SBATCH --output=slurm_m4ca20_alk_pre_%x_%j.out
#SBATCH --error=slurm_m4ca20_alk_pre_%x_%j.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
ENV_DIR="$HOME/mamba_envs/rtm"
PHREEQC_ROOT="$HOME/local/phreeqc-3.8.6-17100"

: "${RST_CAMPAIGN_LABEL:?Set RST_CAMPAIGN_LABEL}"
: "${RST_NB_PART_VALUE:?Set RST_NB_PART_VALUE}"
: "${RST_REACTION_DT_VALUE:?Set RST_REACTION_DT_VALUE}"
: "${RST_SEGMENTATION_N_VALUE:=4}"
: "${RST_CAMPAIGN_DATE:=20260624}"

cd "$ROOT"

export PATH="$ENV_DIR/bin:$PATH"
export LD_LIBRARY_PATH="$ENV_DIR/lib:${LD_LIBRARY_PATH:-}"
export CPATH="$ENV_DIR/include:$ENV_DIR/include/suitesparse:${CPATH:-}"
export LIBRARY_PATH="$ENV_DIR/lib:${LIBRARY_PATH:-}"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMEXPR_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export RST_PHREEQC_EXE="$PHREEQC_ROOT/bin/phreeqc"
export RST_PHREEQC_DB="$PHREEQC_ROOT/database/phreeqc.dat"
export RST_STRICT_TOPO_BACKBONE=1
export RST_ALK_PARALLEL_STAGE=precheck
export RST_ALK_CASE_EXECUTABLE="$ROOT/Code/Release/ReactiveTransportPart"
export RST_ALK_CASE_OUTPUT_DIR="$ROOT/Output/Manuscript4_alkalinity_strength_gypsum_calcite_DFN3_ca20_${RST_CAMPAIGN_LABEL}_${RST_CAMPAIGN_DATE}_parallel_server"
export RST_ALK_CASE_DOMAIN_NAME="Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt${RST_REACTION_DT_VALUE}s_p16_a2p5_domain.txt"
export RST_ALK_CASE_SIMULATION_NAME="Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt${RST_REACTION_DT_VALUE}s_p16_a2p5_sim.txt"
export RST_ALK_CASE_DFN_NAME="song_selected_10cm/p16_a2p5/p16_a2p5_raw_filemode.txt"
export RST_ALK_CASE_NPART="$RST_NB_PART_VALUE"
export RST_ALK_CASE_REACTION_DT="$RST_REACTION_DT_VALUE"
export RST_ALK_CASE_SEGMENTATION_N="$RST_SEGMENTATION_N_VALUE"
export RST_ALK_CA_MMOL_PER_KGW=20
export RST_ALK_S6_MMOL_PER_KGW=20

rm -rf "$RST_ALK_CASE_OUTPUT_DIR"
"$ENV_DIR/bin/python" scripts/run_alkalinity_strength_gypsum_calcite_cases.py
