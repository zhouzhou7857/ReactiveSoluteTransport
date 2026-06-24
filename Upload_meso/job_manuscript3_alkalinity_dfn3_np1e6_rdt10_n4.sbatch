#!/bin/bash
#SBATCH --job-name=m3_alk_rdt10n4
#SBATCH --time=03-00:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=96GB
#SBATCH --output=slurm_m3_alk_rdt10n4_%j.out
#SBATCH --error=slurm_m3_alk_rdt10n4_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

cd /storage/simple/users/zhouw/work_reactive_transport_dfn

ENV_DIR="$HOME/mamba_envs/rtm"
PHREEQC_ROOT="$HOME/local/phreeqc-3.8.6-17100"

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

export RST_ALK_CASE_EXECUTABLE="/storage/simple/users/zhouw/work_reactive_transport_dfn/Code/Release/ReactiveTransportPart"
export RST_ALK_CASE_OUTPUT_DIR="/storage/simple/users/zhouw/work_reactive_transport_dfn/Output/Manuscript3_alkalinity_strength_gypsum_calcite_DFN3_np1e6_rdt10_n4_20260620_stricttopo_server"
export RST_ALK_CASE_DOMAIN_NAME="Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt10s_p16_a2p5_domain.txt"
export RST_ALK_CASE_SIMULATION_NAME="Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt10s_p16_a2p5_sim.txt"
export RST_ALK_CASE_DFN_NAME="song_selected_10cm/p16_a2p5/p16_a2p5_raw_filemode.txt"
export RST_ALK_CASE_NPART=1000000
export RST_ALK_CASE_REACTION_DT=10
export RST_ALK_CASE_SEGMENTATION_N=4

echo "[start] $(date --iso-8601=seconds)"
echo "[output] $RST_ALK_CASE_OUTPUT_DIR"
echo "[domain] $RST_ALK_CASE_DOMAIN_NAME"
echo "[simulation] $RST_ALK_CASE_SIMULATION_NAME"
echo "[dfn] $RST_ALK_CASE_DFN_NAME"
echo "[npart] $RST_ALK_CASE_NPART"
echo "[reaction_dt] $RST_ALK_CASE_REACTION_DT"
echo "[segmentation_n] $RST_ALK_CASE_SEGMENTATION_N"
echo "[phreeqc] $RST_PHREEQC_EXE"

test -x "$RST_ALK_CASE_EXECUTABLE"
test -x "$RST_PHREEQC_EXE"
test -f "$RST_PHREEQC_DB"
test -f "Input/Domain_files/$RST_ALK_CASE_DOMAIN_NAME"
test -f "Input/Simulation_files/$RST_ALK_CASE_SIMULATION_NAME"
test -f "Input/DFN_files/$RST_ALK_CASE_DFN_NAME"

"$ENV_DIR/bin/python" scripts/run_alkalinity_strength_gypsum_calcite_cases.py

echo "[done] $(date --iso-8601=seconds)"
