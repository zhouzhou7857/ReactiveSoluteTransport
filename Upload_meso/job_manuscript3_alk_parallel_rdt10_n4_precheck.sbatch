#!/bin/bash
#SBATCH --job-name=m3alk10_pre
#SBATCH --time=04:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32GB
#SBATCH --output=slurm_m3_alk_parallel_rdt10_pre_%j.out
#SBATCH --error=slurm_m3_alk_parallel_rdt10_pre_%j.err
#SBATCH --mail-type=FAIL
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
export RST_ALK_PARALLEL_STAGE=precheck
export RST_ALK_CASE_EXECUTABLE="/storage/simple/users/zhouw/work_reactive_transport_dfn/Code/Release/ReactiveTransportPart"
export RST_ALK_CASE_OUTPUT_DIR="/storage/simple/users/zhouw/work_reactive_transport_dfn/Output/Manuscript3_alkalinity_strength_gypsum_calcite_DFN3_np1e6_rdt10_n4_20260620_parallel_stricttopo_server"
export RST_ALK_CASE_DOMAIN_NAME="Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt10s_p16_a2p5_domain.txt"
export RST_ALK_CASE_SIMULATION_NAME="Manuscript2_dfn3_reaction_dt_sensitivity_ca25_dp1500_np1e6_n4_20260607_rdt10s_p16_a2p5_sim.txt"
export RST_ALK_CASE_DFN_NAME="song_selected_10cm/p16_a2p5/p16_a2p5_raw_filemode.txt"
export RST_ALK_CASE_NPART=1000000
export RST_ALK_CASE_REACTION_DT=10
export RST_ALK_CASE_SEGMENTATION_N=4
rm -rf "$RST_ALK_CASE_OUTPUT_DIR"
"$ENV_DIR/bin/python" scripts/run_alkalinity_strength_gypsum_calcite_cases.py
