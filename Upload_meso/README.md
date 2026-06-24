# Upload_meso

This directory is the local staging area for files that should be uploaded to
the Meso server project:

```text
meso-umontpellier:/home/zhouw/work_reactive_transport_dfn
```

Keep the same relative paths as the remote project root.

Examples:

```text
Upload_meso/Input/DFN_files/case_dfn.txt
Upload_meso/Input/Simulation_files/case_sim.txt
Upload_meso/scripts/run_case.py
Upload_meso/job_case.sbatch
```

After sync, they become:

```text
~/work_reactive_transport_dfn/Input/DFN_files/case_dfn.txt
~/work_reactive_transport_dfn/Input/Simulation_files/case_sim.txt
~/work_reactive_transport_dfn/scripts/run_case.py
~/work_reactive_transport_dfn/job_case.sbatch
```

Run a dry-run first:

```bash
./Upload_meso/sync_to_meso.sh --dry-run
```

Upload:

```bash
./Upload_meso/sync_to_meso.sh
```

Upload and submit a Slurm job in the remote project root:

```bash
./Upload_meso/sync_to_meso.sh --submit job_case.sbatch
```

Use `--delete` only when you want files removed from the remote side if they
were removed from this staging directory.

## Manuscript3 np1e6 rdt10 n4 rerun

Prepared job set:

```text
job_manuscript3_np1e6_rdt10_n4_pressure_array.sbatch
job_manuscript3_np1e6_rdt10_n4_postprocess.sbatch
scripts/submit_manuscript3_np1e6_rdt10_n4.sh
scripts/postprocess_manuscript3_np1e6_rdt10_n4.py
```

This reruns:

- `Output/Manuscript2_pressure_comparison_dp500_1500_3000_ca25_np1e6_rdt100_n4_20260608`
- `Output/Manuscript2_dfn_flow_aperture_btc_ca25_dp1500_np1e6_rdt100_n4_20260608`

with:

- `np = 1e6`
- `rdt = 10 s`
- `segmentation n = 4`
- `Ca/SO4 = 25 mmol/kgw`
- pressure drops: `500`, `1500`, `3000 Pa`
- DFNs: `p9_a1p5`, `p12_a2p0`, `p16_a2p5`

Recommended upload and submit command:

```bash
REMOTE_DIR=/storage/simple/users/zhouw/work_reactive_transport_dfn \
./Upload_meso/sync_to_meso.sh \
  --remote-dir /storage/simple/users/zhouw/work_reactive_transport_dfn \
  --submit scripts/submit_manuscript3_np1e6_rdt10_n4.sh
```
