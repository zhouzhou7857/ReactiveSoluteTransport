#!/bin/bash
#SBATCH --job-name=m3_np1e6_post
#SBATCH --time=04:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --output=slurm_m3_np1e6_post_%j.out
#SBATCH --error=slurm_m3_np1e6_post_%j.err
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

RUN_500="Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp500_np1e6_rdt25_n2_20260614_fixed"
RUN_1500="Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp1500_np1e6_rdt25_n2_20260614_fixed"
RUN_3000="Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp3000_np1e6_rdt25_n2_20260614_fixed"
COMPARE_ROOT="Output/Manuscript3_pressure_comparison_dp500_1500_3000_ca25_np1e6_rdt25_n2_20260614_fixed"
FIG_DIR="$COMPARE_ROOT/figures"

for run_dir in "$RUN_500" "$RUN_1500" "$RUN_3000"; do
  test -f "$run_dir/summary.csv"
  for case_name in p9_a1p5 p12_a2p0 p16_a2p5; do
    test -f "$run_dir/pt_cases/$case_name/raw_output/DFN_aperture_delta.txt"
    test -f "$run_dir/btc_cases/$case_name/initial/raw_output/cdf.txt"
    test -f "$run_dir/btc_cases/$case_name/final/raw_output/cdf.txt"
  done
done

mkdir -p "$FIG_DIR"

PRESSURE_RUNS="500 Pa|500|$RUN_500;1500 Pa|1500|$RUN_1500;3000 Pa|3000|$RUN_3000"

RST_PRESSURE_RUNS="$PRESSURE_RUNS" \
RST_PRESSURE_COMPARE_OUT="$FIG_DIR" \
RST_PRESSURE_BASELINE_LABEL="1500 Pa" \
RST_PRESSURE_BTC_KIND=pdf \
"$ENV_DIR/bin/python" scripts/plot_manuscript_pressure_comparison.py

RST_PRESSURE_RUNS="$PRESSURE_RUNS" \
RST_PRESSURE_COMPARE_OUT="$FIG_DIR" \
RST_PRESSURE_BASELINE_LABEL="1500 Pa" \
RST_PRESSURE_BTC_KIND=cdf \
"$ENV_DIR/bin/python" scripts/plot_manuscript_pressure_comparison.py

RST_PRESSURE_RUNS="$PRESSURE_RUNS" \
RST_PRESSURE_COMPARE_OUT="$FIG_DIR" \
"$ENV_DIR/bin/python" scripts/plot_manuscript_pressure_volume_vs_x.py

cat > "$COMPARE_ROOT/README.md" <<'README'
# Manuscript3 pressure comparison

This comparison repeats the Manuscript2 pressure-comparison workflow with the Manuscript3 baseline settings.

Base settings:
- Cases: DFN 1 `p9_a1p5`, DFN 2 `p12_a2p0`, DFN 3 `p16_a2p5`
- Pressure drops: `500 Pa`, `1500 Pa`, `3000 Pa`
- Ca/SO4: `25 mmol/kgw`
- Particle count: `np = 1e6`
- Reaction time step: `25 s`
- Segmentation number: `n = 2`
- Injection duration: `1e7 s`
- PHREEQC reference mode: `total_initial_aoverv`
- Reaction area: total DFN reference area from the initial local A/V correction
- Initial and final BTCs are included for each pressure.

Source runs:
- `500 Pa`: `Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp500_np1e6_rdt25_n2_20260614_fixed`
- `1500 Pa`: `Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp1500_np1e6_rdt25_n2_20260614_fixed`
- `3000 Pa`: `Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp3000_np1e6_rdt25_n2_20260614_fixed`

Main outputs:
- `figures/paper_fig_pressure_comparison_vertical.png`
- `figures/paper_fig_pressure_comparison_vertical.pdf`
- `figures/paper_fig_pressure_comparison_vertical_cdf.png`
- `figures/paper_fig_pressure_comparison_vertical_cdf.pdf`
- `figures/paper_fig_cumulative_volume_vs_x_pressure_panels.png`
- `figures/paper_fig_cumulative_volume_vs_x_pressure_panels.pdf`
- `figures/pressure_comparison_summary.csv`
- `figures/pressure_cumulative_volume_vs_x_profiles.csv`
README

echo "[done] wrote $COMPARE_ROOT"
