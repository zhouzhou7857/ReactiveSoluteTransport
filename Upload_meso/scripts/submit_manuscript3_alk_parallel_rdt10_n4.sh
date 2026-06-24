#!/usr/bin/env bash
set -euo pipefail
cd /storage/simple/users/zhouw/work_reactive_transport_dfn
pre=$(sbatch --parsable job_manuscript3_alk_parallel_rdt10_n4_precheck.sbatch)
echo "Submitted rdt10 alk precheck: $pre"
cases=$(sbatch --parsable --dependency=afterok:${pre%%;*} job_manuscript3_alk_parallel_rdt10_n4_case_array.sbatch)
echo "Submitted rdt10 alk cases: $cases"
post=$(sbatch --parsable --dependency=afterok:${cases%%;*} job_manuscript3_alk_parallel_rdt10_n4_postprocess.sbatch)
echo "Submitted rdt10 alk postprocess: $post"
