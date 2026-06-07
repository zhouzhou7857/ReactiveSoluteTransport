# ReactiveSoluteTransport (V7)

ReactiveSoluteTransport is a 2D DFN-based reactive solute transport code.
The current V7 branch keeps the PHREEQC-derived single-mineral gypsum scaling
workflow and the offline calcite-gypsum co-scaling mode, and adds stronger
runtime configurability, clearer precheck/benchmark workflows, and more
complete diagnostics/validation outputs for DFN, transport, and chemistry.

## What This Version Is Best For

- Supersaturated Ca-SO4 water in gypsum fractures.
- Calcite-gypsum co-scaling from supersaturated Ca-SO4-alkalinity water.
- Precipitation-driven aperture reduction and flow redistribution.
- Cases where chemistry can be represented by a PHREEQC-derived cumulative
  mineral-volume law and then scaled by particle representative volume.
- Offline-response-surface studies where calcite and gypsum precipitation are
  tabulated as `F_calcite(t,R)` and `F_gypsum(t,R)`, with
  `R = alkalinity / sulfate`.
- Benchmarking and manuscript-style reruns that need reproducible summaries,
  validation reports, per-segment mineral budgets, particle chemistry
  snapshots, and archived rerun commands.

## Core Chemistry Mechanism

This code uses a PHREEQC-derived cumulative mineral-volume law and applies it
inside the PT solver by scaling each particle with its representative injected
water volume. The executable does not define the PHREEQC reference system by
itself; that choice is made by the workflow script that prepares the PHREEQC
input and the simulation `V_ref`.

1. Build a reference cumulative law from PHREEQC.

   The code currently supports three runtime chemistry paths:

   - default double-exponential cumulative law:

     ```text
     F_ref(t) = A1*(1-exp(-k1*t)) + A2*(1-exp(-k2*t)) + L*t
     ```

   - rational precipitation law:

     ```text
     F_ref(t) = Pinf * [
       1 - w*(1+a10*t)^(-1/9)
         - (1-w)*(1+a2*t)^(-1)
     ]
     ```

   - co-scaling response-surface law, where each mineral has its own
     `F_m(t,R)` with the same rational form.

2. For a transport step from `t_start` to `t_end`, compute the reference
   mineral-volume increment:

   ```text
   DeltaV_ref = F_ref(t_end) - F_ref(t_start)
   ```

3. Scale to each particle using its representative water volume:

   ```text
   DeltaV_particle = DeltaV_ref * (V_particle / V_ref)
   ```

4. Convert mineral-volume change to aperture change and update the DFN:

   ```text
   db = dV_total / (segment_length * thickness * 2)
   ```

For precipitation, `dV_total` is negative, so aperture decreases over time.
The V7 code keeps this aperture mapping unchanged.

## Runtime Chemistry Modes

Chemistry mode is selected at runtime with `RST_CHEM_MODE`.

### 1. `single_mineral`

This is the backward-compatible default path when `RST_CHEM_MODE` is unset.
It uses one cumulative `F_ref(t)` curve for gypsum and scales it by
`V_particle / V_ref`.

### 2. `custom_delta_v`

This mode lets you prescribe the double-exponential cumulative law directly:

```bash
export RST_CHEM_MODE=custom_delta_v
export RST_DELTA_V_A1=<A1>
export RST_DELTA_V_K1=<k1>
export RST_DELTA_V_A2=<A2>
export RST_DELTA_V_K2=<k2>
export RST_DELTA_V_L=<L>
```

### 3. `rational_precipitation`

This mode uses a PHREEQC-fitted rational precipitation law:

```bash
export RST_CHEM_MODE=rational_precipitation
export RST_RATIONAL_PINF=<Pinf>
export RST_RATIONAL_WEIGHT=<w>
export RST_RATIONAL_A10=<a10>
export RST_RATIONAL_A2=<a2>
```

This is useful when the rational-law parameters are already known from an
offline PHREEQC fit.

### 4. `coscaling_response_surface`

This is the two-mineral reduced-order mode:

```bash
export RST_CHEM_MODE=coscaling_response_surface
export RST_COSCALE_TABLE=/absolute/path/to/coscaling_response_surface_params.csv
export RST_INIT_CA_MOL_PER_M3=150
export RST_INIT_SO4_MOL_PER_M3=150
export RST_INIT_ALK_MOL_PER_M3=<R*150>
export RST_CALCITE_MOLAR_VOLUME=3.69e-5
export RST_GYPSUM_MOLAR_VOLUME=7.39e-5
```

If `RST_CHEM_MODE=coscaling_response_surface` is set without
`RST_COSCALE_TABLE`, the executable exits with a clear error.

If an unknown chemistry mode is supplied, V7 prints a warning and falls back
to `single_mineral`.

## Shared Runtime Overrides

V7 supports these useful runtime overrides from environment variables:

```text
RST_CHEM_MODE
RST_DELTA_V_A1
RST_DELTA_V_K1
RST_DELTA_V_A2
RST_DELTA_V_K2
RST_DELTA_V_L
RST_RATIONAL_PINF
RST_RATIONAL_WEIGHT
RST_RATIONAL_A10
RST_RATIONAL_A2
RST_DELTA_V_VREF
RST_FRACTURE_THICKNESS
RST_USE_VP_WIDTH_CORRECTION
RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR
RST_EFFECTIVE_DIFFUSION_COEFFICIENT
RST_EFFECTIVE_DIFFUSION_TIME
```

These overrides let the same executable serve manuscript runs, benchmark runs,
precheck runs, and reduced-order chemistry tests.

## Single-Mineral Reference-System Choices

The PT algorithm is unchanged across reference-system definitions. Only the
PHREEQC reference system, `F_ref(t)`, and `V_ref` differ.

Three gypsum reference-system choices are currently documented in the project
workflows:

- legacy total-injection workflow:
  `V_ref = Q_in * t_injection`, with PHREEQC area equal to the active DFN
  two-wall fracture area;
- historical single-particle workflow:
  `V_ref = V_particle`, with
  `A_ref = A_particle = 2 * V_particle^(2/3)`;
- manuscript total-injection initial-A/V workflow:
  `V_ref = Q_in * t_injection`, with
  `A_ref = V_ref * 2 / b_mean_initial`, where `b_mean_initial` is the
  length-weighted mean initial aperture.

## Calcite-Gypsum Co-Scaling Mode

The response-surface CSV must have the header:

```text
R,calcite_Pinf,calcite_w,calcite_a10,calcite_a2,gypsum_Pinf,gypsum_w,gypsum_a10,gypsum_a2
```

Each mineral uses:

```text
F_m(t,R) = Pinf_m(R) * [
  1 - w_m(R)*(1+a10_m(R)*t)^(-1/9)
    - (1-w_m(R))*(1+a2_m(R)*t)^(-1)
]
```

### Interpolation and validation rules in V7

V7 now documents and enforces the response-surface assumptions more clearly:

- `R` must be strictly positive.
- CSV rows must be strictly sorted in ascending `R`.
- At least 2 `R` rows are required.
- `a10` and `a2` must be non-negative.
- `w` is clamped to `[0,1]`.
- interpolation is performed in `log(R)`;
- `abs(Pinf)`, `a10`, and `a2` use log-linear interpolation;
- `w` uses linear interpolation;
- out-of-range `R` values are clamped to the nearest tabulated `R` with a
  one-time warning.

### Particle chemistry tracked in V7

In co-scaling mode, particles carry:

- `ca_moles`
- `alkalinity_moles`
- `sulfate_moles`
- `chemistry_R`

For one particle crossing a segment:

```text
dV_calcite = [F_calcite(t_end,R)-F_calcite(t_start,R)] * V_particle/Vref
dV_gypsum  = [F_gypsum(t_end,R)-F_gypsum(t_start,R)] * V_particle/Vref
```

Calcite consumes one Ca and one alkalinity proxy. Gypsum consumes one Ca and
one sulfate. If requested precipitation exceeds particle-level availability,
V7 scales both mineral increments by the same limiting factor and clamps the
remaining particle inventories to non-negative values.

Segment aperture is still updated only from total mineral volume:

```text
dV_total = dV_calcite + dV_gypsum
db = dV_total / (segment_length * thickness * 2)
```

During execution, V7 also writes a loaded response-surface summary to:

```text
Output/response_surface_loaded_summary.txt
```

## Formal Co-Scaling Workflow in V7

V7 contains a more complete offline/online benchmark toolchain.

### 1. Build the offline response surface

Use:

```bash
python3 scripts/generate_calcite_gypsum_coscaling_surface.py
```

This script now does more than just fit a CSV. It can:

- generate PHREEQC input files over an `R` grid;
- run PHREEQC offline;
- parse selected outputs;
- convert mineral transfers to signed mineral volumes;
- fit rational-law parameters for calcite and gypsum separately;
- validate monotonicity and fit quality;
- write `coscaling_response_surface_params.csv`;
- write `fit_metrics.csv`;
- write `pt_environment_summary.txt`;
- write a dedicated README in the output folder;
- generate raw-vs-fit figures, parameter-summary figures, saturation-index
  figures, and fitted-surface heatmaps.

### 2. Run the formal PT benchmark

Use:

```bash
python3 scripts/run_calcite_gypsum_coscaling_formal_PT.py
```

This script consumes the offline response surface and runs isolated PT-DFN
cases without calling PHREEQC during PT. In V7 it additionally:

- creates per-case working directories;
- creates reproducible case-specific input files;
- stores run metadata and environment snapshots;
- writes per-case `segment_summary.csv`;
- writes aperture time series;
- writes particle chemistry final statistics;
- writes particle volume consistency summaries;
- writes validation reports;
- writes per-case README files;
- generates comparison figures across all `R` cases;
- writes a root benchmark README and a rerun shell script.

The current formal benchmark default dataset is still rooted at:

```text
Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/
```

and the default formal PT script uses:

```text
R = 0.010, 0.129, 0.359, 1.000
```

## Single-Gypsum Fallback

Backward compatibility is preserved. If `RST_CHEM_MODE` is unset, the
executable uses `single_mineral`. To force the single-mineral path:

```bash
unset RST_CHEM_MODE
unset RST_COSCALE_TABLE
export RST_CHEM_MODE=single_mineral
```

For the previous gypsum-only PHREEQC-fitted workflow, continue using:

```bash
python3 scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py
```

That workflow normally uses one reference gypsum curve `F_ref(t)` and scales
particles by `V_particle / V_ref`.

## Main Workflow

1. Read domain, simulation, and DFN input files.
2. Build or load the DFN.
3. Optionally run precheck-only mode (`simulation_mode == 1`) to write initial
   transport diagnostics and exit before transport.
4. Configure runtime chemistry mode from environment variables.
5. Run reactive particle transport with `reaction_dt`.
6. Accumulate mineral-volume change on segments and convert it to aperture
   change.
7. Recompute flow / backbone connectivity when geometry changes require it.
8. Export summaries, DFN snapshots, BTC-related outputs, chemistry snapshots,
   validation files, and benchmark figures.

## Input Files and Parameters

The V7 executable reads file names from:

```text
Input/File_names.txt
```

which points to:

- one domain file;
- one simulation file;
- one DFN file;
- optionally one chemistry-related file name placeholder.

The simulation input now explicitly supports these chemistry-relevant values:

- `t_injection`
- `output_interval`
- `reaction_dt`
- `mineral_volume_reference_water_volume`
- `fracture_out_of_plane_thickness`
- `simulation_mode`

`simulation_mode == 1` is used as a precheck mode that writes initial
transport diagnostics and exits before particle transport.

## V7 Diagnostics and Outputs

Compared with the older README, V7 now exposes more diagnostics directly from
code and scripts.

### Core executable outputs

Common useful outputs include:

- `Output/DFN_raw.txt`: generated/read DFN before backbone filtering.
- `Output/response_surface_loaded_summary.txt`: loaded co-scaling summary.
- `Output/particle_chemistry_state_snapshots.csv`: particle-level chemistry
  snapshots in co-scaling mode.
- `Output/segment_calcite_volume_change.csv`
- `Output/segment_gypsum_volume_change.csv`
- `Output/segment_total_mineral_volume_change.csv`
- `Output/DFN_aperture_delta.txt`

### Formal PT postprocessed outputs

The formal PT workflow also writes:

- `case_summary.csv`
- `R_*/segment_summary.csv`
- `R_*/aperture_timeseries.csv`
- `R_*/particle_chemistry_final_stats.csv`
- `R_*/particle_volume_summary.csv`
- `R_*/validation_report.txt`
- `R_*/README.md`
- `figures/` cross-case comparison plots
- `run_all_coscaling_PT_cases.sh`

## Source Code Entry Points

- `Code/src/PERFORM.cpp`
- `Code/src/Transport/Transport.cpp`
- `Code/src/Chemistry/Chemistry.cpp`
- `Code/src/Input_Output/Parameters.cpp`

## Notes on V7 vs the Old README

The old README was still titled `ReactiveSoluteTransport (V6)` and mainly
focused on the chemistry description. V7 keeps the same core physics, but the
branch now also documents:

- explicit runtime chemistry-mode switching;
- precheck-only execution mode;
- stronger response-surface validation;
- particle-level co-scaling chemistry bookkeeping;
- reproducible formal PT benchmark orchestration;
- richer diagnostics, summaries, validation reports, and figures.
