#!/bin/bash
set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
DATE_TAG=${RST_CAMPAIGN_DATE:-20260624}
ALK_ARRAY_LIMIT=${RST_ALK_ARRAY_LIMIT:-3}

cd "$ROOT"

label=np1e6_rdt25_n4
export_vars="ALL,RST_CAMPAIGN_LABEL=${label},RST_NB_PART_VALUE=1000000,RST_REACTION_DT_VALUE=25,RST_SEGMENTATION_N_VALUE=4,RST_CAMPAIGN_DATE=${DATE_TAG}"

echo "[submit] Manuscript4 Ca20 alkalinity strength"
echo "[date] ${DATE_TAG}"
echo "[array limit] ${ALK_ARRAY_LIMIT}"

pre=$(sbatch --parsable \
  --job-name="m4ca20_a_pre_${label}" \
  --export="${export_vars}" \
  Upload_meso/job_manuscript4_ca20_alk_precheck.sbatch)

cases=$(sbatch --parsable \
  --dependency=afterok:"${pre}" \
  --array="0-2%${ALK_ARRAY_LIMIT}" \
  --job-name="m4ca20_a_${label}" \
  --export="${export_vars}" \
  Upload_meso/job_manuscript4_ca20_alk_case_array.sbatch)

post=$(sbatch --parsable \
  --dependency=afterok:"${cases}" \
  --job-name="m4ca20_a_post_${label}" \
  --export="${export_vars}" \
  Upload_meso/job_manuscript4_ca20_alk_postprocess.sbatch)

echo "precheck: ${pre}"
echo "case array: ${cases}"
echo "postprocess: ${post}"
