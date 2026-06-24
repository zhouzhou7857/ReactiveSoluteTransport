#!/bin/bash
set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
DATE_TAG=${RST_CAMPAIGN_DATE:-20260621}
ARRAY_LIMIT=${RST_M4_ARRAY_LIMIT:-1}

cd "$ROOT"

echo "[submit] Manuscript4 sensitivity campaign"
echo "[date] ${DATE_TAG}"
echo "[array limit per category] ${ARRAY_LIMIT}"

rdt_job=$(sbatch --parsable \
  --array=0-6%${ARRAY_LIMIT} \
  --job-name=m4sens_rdt \
  --export=ALL,RST_SENS_KIND=rdt,RST_CAMPAIGN_DATE="${DATE_TAG}" \
  Upload_meso/job_manuscript4_sensitivity_case_array.sbatch)

np_job=$(sbatch --parsable \
  --array=0-3%${ARRAY_LIMIT} \
  --job-name=m4sens_np \
  --export=ALL,RST_SENS_KIND=np,RST_CAMPAIGN_DATE="${DATE_TAG}" \
  Upload_meso/job_manuscript4_sensitivity_case_array.sbatch)

seg_job=$(sbatch --parsable \
  --array=0-3%${ARRAY_LIMIT} \
  --job-name=m4sens_seg \
  --export=ALL,RST_SENS_KIND=seg,RST_CAMPAIGN_DATE="${DATE_TAG}" \
  Upload_meso/job_manuscript4_sensitivity_case_array.sbatch)

post_job=$(sbatch --parsable \
  --dependency=afterok:${rdt_job}:${np_job}:${seg_job} \
  --job-name=m4sens_post \
  --export=ALL,RST_CAMPAIGN_DATE="${DATE_TAG}" \
  Upload_meso/job_manuscript4_sensitivity_postprocess.sbatch)

echo "rdt array: ${rdt_job}"
echo "particle-number array: ${np_job}"
echo "segmentation array: ${seg_job}"
echo "postprocess: ${post_job}"
