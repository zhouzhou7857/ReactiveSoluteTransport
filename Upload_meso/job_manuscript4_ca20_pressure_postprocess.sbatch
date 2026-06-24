#!/bin/bash
#SBATCH --job-name=m4ca20_press_post
#SBATCH --time=04:00:00
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@gm_base
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32GB
#SBATCH --output=slurm_m4ca20_pressure_post_%x_%j.out
#SBATCH --error=slurm_m4ca20_pressure_post_%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=wenyu.zhou@umontpellier.fr

set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
ENV_DIR="$HOME/mamba_envs/rtm"

: "${RST_CAMPAIGN_LABEL:?Set RST_CAMPAIGN_LABEL}"
: "${RST_CAMPAIGN_DATE:=20260622}"

cd "$ROOT"

export PATH="$ENV_DIR/bin:$PATH"
export LD_LIBRARY_PATH="$ENV_DIR/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMEXPR_NUM_THREADS="$SLURM_CPUS_PER_TASK"

RUN_500="Manuscript4_random_inlet_dfn_flow_aperture_btc_ca20_dp500_${RST_CAMPAIGN_LABEL}_${RST_CAMPAIGN_DATE}_server"
RUN_1500="Manuscript4_random_inlet_dfn_flow_aperture_btc_ca20_dp1500_${RST_CAMPAIGN_LABEL}_${RST_CAMPAIGN_DATE}_server"
RUN_3000="Manuscript4_random_inlet_dfn_flow_aperture_btc_ca20_dp3000_${RST_CAMPAIGN_LABEL}_${RST_CAMPAIGN_DATE}_server"
COMPARE_TAG="Manuscript4_random_inlet_pressure_comparison_dp500_1500_3000_ca20_${RST_CAMPAIGN_LABEL}_${RST_CAMPAIGN_DATE}_server"
FIG_DIR="Output/${COMPARE_TAG}/figures"

for run in "$RUN_500" "$RUN_1500" "$RUN_3000"; do
  test -f "Output/${run}/summary.csv"
  for case in p9_a1p5 p12_a2p0 p16_a2p5; do
    test -f "Output/${run}/pt_cases/${case}/raw_output/DFN_aperture_delta.txt"
    test -f "Output/${run}/btc_cases/${case}/initial/raw_output/pdf.txt"
    test -f "Output/${run}/btc_cases/${case}/final/raw_output/pdf.txt"
  done
done

mkdir -p "$FIG_DIR"

export RST_BTC_REBIN_SUFFIX=
export RST_BTC_XTICK_DECADE_STEP=2
export RST_PRESSURE_RUNS="500 Pa|500|Output/${RUN_500};1500 Pa|1500|Output/${RUN_1500};3000 Pa|3000|Output/${RUN_3000}"
export RST_PRESSURE_COMPARE_OUT="$FIG_DIR"
export RST_PRESSURE_BASELINE_LABEL="1500 Pa"
export RST_PRESSURE_BTC_XMIN=1e2
export RST_PRESSURE_BTC_XMAX=1e8
export RST_PRESSURE_BTC_YMIN=1e-8
export RST_PRESSURE_BTC_YMAX=1e-3
export RST_PRESSURE_SHOW_INITIAL_BTC=1

RST_PRESSURE_BTC_KIND=pdf "$ENV_DIR/bin/python" scripts/plot_manuscript_pressure_comparison.py
RST_PRESSURE_BTC_KIND=cdf "$ENV_DIR/bin/python" scripts/plot_manuscript_pressure_comparison.py
"$ENV_DIR/bin/python" scripts/plot_manuscript_pressure_volume_vs_x.py

export RST_RUN_ROOT="Output/${RUN_1500}"
export RST_MECHANISM_BTC_XMIN=1e2
export RST_MECHANISM_BTC_XMAX=1e8
export RST_MECHANISM_BTC_YMIN=1e-8
export RST_MECHANISM_BTC_YMAX=1e-3
RST_MECHANISM_BTC_KIND=pdf "$ENV_DIR/bin/python" scripts/plot_song_selected_paper_mechanism_figures.py
RST_MECHANISM_BTC_KIND=cdf "$ENV_DIR/bin/python" scripts/plot_song_selected_paper_mechanism_figures.py

cat > "Output/${COMPARE_TAG}/README.md" <<EOF
# Manuscript4 random-inlet pressure comparison

- campaign: \`${RST_CAMPAIGN_LABEL}\`
- pressure drops: \`500 Pa\`, \`1500 Pa\`, \`3000 Pa\`
- Ca/SO4: \`20 mmol/kgw\`
- PHREEQC reference mode: \`total_initial_aoverv\`
- inlet injection allocation: stochastic weighted sampling by current inlet flux
- reactive PT settings: \`Np = 1e6\`, \`rdt = 25 s\`, \`segmentation_n = 4\`
- BTC settings: \`Np = 1e6\`, \`Nt = 200\`, \`t_max = 1e8 s\`, initial and final BTC included

Source runs:
- \`Output/${RUN_500}\`
- \`Output/${RUN_1500}\`
- \`Output/${RUN_3000}\`

Mechanism overview figures are generated in:
- \`Output/${RUN_1500}/figures/paper_mechanism\`
EOF

echo "[done] pressure postprocess ${COMPARE_TAG}"
