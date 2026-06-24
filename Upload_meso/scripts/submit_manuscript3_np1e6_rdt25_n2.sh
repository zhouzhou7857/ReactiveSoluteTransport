#!/usr/bin/env bash
set -euo pipefail

cd /storage/simple/users/zhouw/work_reactive_transport_dfn

array_submit="$(sbatch --parsable job_manuscript3_np1e6_rdt25_n2_pressure_array.sbatch)"
array_job_id="${array_submit%%;*}"
echo "Submitted pressure array: ${array_submit}"

post_submit="$(sbatch --parsable --dependency=afterok:${array_job_id} job_manuscript3_np1e6_rdt25_n2_postprocess.sbatch)"
echo "Submitted postprocess job: ${post_submit}"
echo "Monitor with: squeue -u zhouw"

