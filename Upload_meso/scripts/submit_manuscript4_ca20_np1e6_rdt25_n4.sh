#!/bin/bash
set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
DATE_TAG=${RST_CAMPAIGN_DATE:-20260622}
PRESSURE_ARRAY_LIMIT=${RST_PRESSURE_ARRAY_LIMIT:-3}

cd "$ROOT"

echo "[submit] Manuscript4 Ca20 random-inlet pressure/mechanism rerun"
echo "[date] ${DATE_TAG}"
echo "[limit] pressure=%${PRESSURE_ARRAY_LIMIT}"

label=np1e6_rdt25_n4
export_vars="ALL,RST_CAMPAIGN_LABEL=${label},RST_NB_PART_VALUE=1000000,RST_REACTION_DT_VALUE=25,RST_SEGMENTATION_N_VALUE=4,RST_BTC_NB_PART_VALUE=1000000,RST_BTC_T_MAX_VALUE=1e8,RST_BTC_REACTION_DT_VALUE=1e8,RST_BTC_NT_VALUE=200,RST_CAMPAIGN_DATE=${DATE_TAG}"

array_job=$(sbatch --parsable --array="0-2%${PRESSURE_ARRAY_LIMIT}" --job-name="m4ca20_p_${label}" --export="${export_vars}" Upload_meso/job_manuscript4_ca20_pressure_array.sbatch)
post_job=$(sbatch --parsable --dependency=afterok:"${array_job}" --job-name="m4ca20_pst_${label}" --export="${export_vars}" Upload_meso/job_manuscript4_ca20_pressure_postprocess.sbatch)

echo "pressure/mechanism array: ${array_job}"
echo "postprocess: ${post_job}"
echo "[submitted] Monitor with: squeue -u zhouw"
