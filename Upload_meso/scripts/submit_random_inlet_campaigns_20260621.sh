#!/bin/bash
set -euo pipefail

ROOT=/storage/simple/users/zhouw/work_reactive_transport_dfn
cd "$ROOT"

DATE_TAG=20260621

submit_pressure() {
  local label="$1"
  local np="$2"
  local rdt="$3"
  local nseg="$4"
  local array_spec="$5"
  local mem="${6:-96GB}"
  local export_vars="ALL,RST_CAMPAIGN_LABEL=${label},RST_NB_PART_VALUE=${np},RST_REACTION_DT_VALUE=${rdt},RST_SEGMENTATION_N_VALUE=${nseg},RST_BTC_NB_PART_VALUE=1000000,RST_BTC_T_MAX_VALUE=1e8,RST_BTC_REACTION_DT_VALUE=1e7,RST_BTC_NT_VALUE=250,RST_CAMPAIGN_DATE=${DATE_TAG}"
  local jid
  jid=$(sbatch --parsable --array="${array_spec}" --mem="${mem}" --job-name="m3ri_p_${label}" --export="${export_vars}" Upload_meso/job_random_inlet_pressure_array.sbatch)
  local post
  post=$(sbatch --parsable --dependency=afterok:"${jid}" --job-name="m3ri_pst_${label}" --export="${export_vars}" Upload_meso/job_random_inlet_pressure_postprocess.sbatch)
  echo "pressure ${label}: array=${jid} post=${post}"
}

submit_alk() {
  local label="$1"
  local np="$2"
  local rdt="$3"
  local nseg="$4"
  local array_spec="$5"
  local mem="${6:-96GB}"
  local export_vars="ALL,RST_CAMPAIGN_LABEL=${label},RST_NB_PART_VALUE=${np},RST_REACTION_DT_VALUE=${rdt},RST_SEGMENTATION_N_VALUE=${nseg},RST_CAMPAIGN_DATE=${DATE_TAG}"
  local pre case post
  pre=$(sbatch --parsable --job-name="m3ri_a_pre_${label}" --export="${export_vars}" Upload_meso/job_random_inlet_alk_precheck.sbatch)
  case=$(sbatch --parsable --dependency=afterok:"${pre}" --array="${array_spec}" --mem="${mem}" --job-name="m3ri_a_${label}" --export="${export_vars}" Upload_meso/job_random_inlet_alk_case_array.sbatch)
  post=$(sbatch --parsable --dependency=afterok:"${case}" --job-name="m3ri_a_post_${label}" --export="${export_vars}" Upload_meso/job_random_inlet_alk_postprocess.sbatch)
  echo "alk ${label}: pre=${pre} array=${case} post=${post}"
}

submit_pressure np1e6_rdt25_n4 1000000 25 4 "0-2%3" 96GB
submit_pressure np1e6_rdt10_n4 1000000 10 4 "0-2%3" 96GB
submit_pressure np1e7_rdt10_n4 10000000 10 4 "0-2%1" 128GB

submit_alk np1e6_rdt25_n4 1000000 25 4 "0-2%3" 96GB
submit_alk np1e6_rdt10_n4 1000000 10 4 "0-2%3" 96GB
submit_alk np1e7_rdt10_n4 10000000 10 4 "0-2%1" 128GB
