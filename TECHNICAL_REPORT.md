# Implementation-Based Technical Report

## Scope

This report describes the current active code under `Code/src` and the maintained input format under `Input/`.

## A. Overall purpose

The code simulates particle-based solute transport in a two-dimensional discrete fracture network embedded in a porous matrix. The current main path couples transport to fracture evolution through a PHREEQC-calibrated cumulative mineral-volume law:

- each injected particle carries a representative fluid volume;
- each particle also stores a cumulative reaction age `particle_age`;
- the chemistry module evaluates the cumulative reference law `DeltaV_ref(t)`;
- the mineral-volume increment over one transport interval is
  `DeltaV_ref(t_end) - DeltaV_ref(t_start)`;
- that increment is scaled by `V_particle / Vref`, with optional additional geometry-based factors;
- the accumulated mineral volume on each segment is converted to a segment-averaged aperture increment;
- updated aperture modifies transmissivity and velocity;
- the flow field is recomputed when required.

The older concentration-decay path and empirical `Nb/Nt` aperture laws still exist as legacy code, but they are not the default mechanism on the current main execution path.

The C++ executable treats `Vref` as an input scaling volume. It does not
prescribe whether the PHREEQC reference system represents the whole injection
volume, one particle volume, or another reference volume. The maintained driver
scripts define that reference system and pass `Vref` through the simulation
file and `RST_DELTA_V_VREF`.

## B. Main workflow

### Entry and orchestration

Primary entry:

- `Code/src/PERFORM.cpp`

Main supporting modules:

- `Code/src/Input_Output/Parameters.h/.cpp`
- `Code/src/Domain_Definition/NetworkMeshes.h/.cpp`
- `Code/src/Domain_Definition/DFNComputation.h/.cpp`
- `Code/src/Transport/Transport.h/.cpp`
- `Code/src/Chemistry/Chemistry.h/.cpp`
- `Code/src/Input_Output/Results.h/.cpp`

### Active execution sequence

1. `PERFORM.cpp` constructs `Parameters param`.
2. `Parameters::Parameters()` reads `Input/File_names.txt`, or an override path passed on the command line.
3. `Parameters::read_param()` reads:
   - domain parameters;
   - simulation parameters;
   - DFN mode and DFN parameters.
4. `PERFORM.cpp` resets chemistry defaults, then configures the active chemistry law from:
   - simulation input (`Vref`, `fracture thickness`);
   - optional runtime environment overrides such as `RST_CHEM_MODE`, `RST_DELTA_V_A*`, `RST_DELTA_V_K*`, `RST_DELTA_V_L`, `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR`, and `RST_USE_VP_WIDTH_CORRECTION`.
5. `PERFORM.cpp` selects the DFN construction path:
   - `generation_realistic3/4`:
     `NetworkMeshes(param.density_param, param.exponent_param, param, domain)`
   - all other modes:
     `NetworkMeshes(param.code_path, param.file_name_DFN, domain)`
6. The raw generated network is written to `Output/DFN_raw.txt`.
7. If `backbone=true`, `return_backbone()` extracts the connected flowing network.
8. `Transport::Particles_Transport()` performs stepwise transport and geometry update.
9. `Results` writes `cdf.txt` and `pdf.txt`.
10. Final DFN files are written:
   - `DFN_init.txt`
   - `DFN.txt`
   - `DFN_aperture_delta.txt`

## C. Input format

### File list

`Input/File_names.txt` is now used primarily as a 3-line file:

1. domain file
2. simulation file
3. DFN file

A fourth chemistry line is still accepted for backward compatibility, but the active main path does not read chemistry-input files anymore.

### Simulation file

The simulation file now includes two active chemistry-related inputs at the end:

11. `Vref` `[m^3]`
12. `fracture thickness` `[m]`

These are read in `Parameters.cpp` and then applied in `PERFORM.cpp`.

The current manuscript workflow writes
`Vref = V_total = Q_in * t_injection`. Its PHREEQC area is derived from the
initial fracture area-to-volume ratio, `A_ref/V_ref = 2/b_mean_initial`.
Older total-injection workflows also wrote `Vref = Q_in * t_injection` but
used the whole active DFN physical two-wall area directly. Historical
single-particle workflows wrote `Vref = V_particle`.

## D. DFN construction path

### Current path split

The key switch from the old `generation_realistic3` path to the current one is implemented by two core changes:

1. `Parameters.cpp` reads the parameter set required by `generation_realistic3/4` into `Parameters`.
2. `PERFORM.cpp` routes `generation_realistic3/4` to the constructor-based `NetworkMeshes(double,double,Parameters,Domain)` path instead of the older `NetworkMeshes(code_path,file_name_DFN,domain)` path.

### Current `generation_realistic3` behavior

The active implementation is in the constructor-based branch of `NetworkMeshes.cpp`.

For `generation_realistic3`:

- the loop stops when accumulated density reaches `density_param`;
- fracture center is uniformly sampled in the domain;
- fracture length is generated from `exponent_param`;
- angle is uniformly random in `[0, pi]`;
- aperture is sampled from a truncated lognormal distribution controlled by:
  - `b_min`
  - `b_max`
  - `mean_lnb`
  - `RSD_lnb`
- the current implementation uses the same random draw for both length and aperture sampling, so longer fractures tend to receive larger apertures.

Important note:

- `density_param` is not an exact fracture count target.
- the current `generation_realistic3` path is density-threshold-driven, not count-driven.

## E. Particle model

Each particle stores:

- current position;
- current mesh index;
- previous mesh index;
- mesh and intersection history;
- current time;
- injection time;
- cumulative distance in the current fracture;
- cumulative residence time in the current fracture;
- cumulative chemistry age `particle_age`;
- representative fluid volume `representative_volume`.

Injection assigns:

- inlet position and mesh;
- reset transport counters;
- representative volume based on inlet flux and particle time share:
  `V_particle = |u_inlet| * aperture_inlet * thickness * dt_particle`.

## F. Active chemistry-driven geometry update

### Active mechanism

The active geometry update is now based on the cumulative mineral-volume law in `Chemistry.cpp`.

The reference law is:

`DeltaV_ref(t) = A1 * (1 - exp(-k1 * t)) + A2 * (1 - exp(-k2 * t)) + L * t`

For one particle over one transport interval:

`DeltaV_particle[t_start,t_end] = (DeltaV_ref(t_end) - DeltaV_ref(t_start)) * scale`

where `scale` is:

- always `V_particle / Vref`;
- optionally multiplied by an effective diffusion-height factor;
- optionally multiplied by a Vp-width correction factor.

`Transport.cpp` accumulates these mineral-volume increments per segment, then applies the total segment change through:

`delta_b = delta_V / (segment_length * thickness * 2)`

### Optional scaling controls

The current code supports optional runtime controls:

- `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR`
- `RST_EFFECTIVE_DIFFUSION_COEFFICIENT`
- `RST_EFFECTIVE_DIFFUSION_TIME`
- `RST_USE_VP_WIDTH_CORRECTION`

These are intended for benchmark testing and sensitivity analysis. They are not mandatory on the default path.

### PHREEQC reference-system choices

Three single-gypsum reference-system choices are currently maintained:

1. Legacy total-injection reference:
   - PHREEQC water volume: `V_ref = Q_in * t_injection`.
   - PHREEQC reactive area: active DFN two-wall fracture area.
   - PT scaling: `dV_particle = dF_ref * V_particle/V_ref`.
2. Historical single-particle reference:
   - PHREEQC water volume: `V_ref = V_particle`.
   - PHREEQC reactive area:
     `A_ref = A_particle = 2 * V_particle^(2/3)`.
   - PT scaling remains `dV_particle = dF_ref * V_particle/V_ref`.
3. Current manuscript total-injection initial-A/V reference:
   - PHREEQC water volume: `V_ref = V_total = Q_in * t_injection`.
   - Initial geometry ratio:
     `A_ref/V_ref = 2/b_mean_initial`.
   - PHREEQC reactive area:
     `A_ref = V_ref * 2/b_mean_initial`.
   - For complex DFNs, `b_mean_initial` is the length-weighted mean initial
     aperture.
   - PT scaling remains `dV_particle = dF_ref * V_particle/V_ref`.

These choices change the PHREEQC system used to generate `F_ref(t)`, but they
do not change the C++ transport-reaction coupling algorithm. The current
manuscript choice keeps the chemical reference independent of particle number
while preserving the initial local fracture `A/V` ratio.

## G. Legacy code status

The following legacy interfaces still exist:

- `UpdateReactiveConcentration()`
- `EvaluateReactiveStep()`
- `ComputeAperture()`
- `ComputeDeltaAperture()`
- `NetworkMeshes::ChangeAperture()`
- `NetworkMeshes::ChangeApertureByRatio()`

They are retained for compatibility and historical reference, but they are not the default mechanism on the current main execution path.

## H. Outputs

The current run can produce:

- `Output/DFN_raw.txt`
- `Output/DFN_init.txt`
- `Output/DFN.txt`
- `Output/DFN_aperture_delta.txt`
- `Output/DFN_step*.txt`
- `Output/particle_positions_t*.csv`
- `Output/mineral_volume_timeseries.csv`
- `Output/cdf.txt`
- `Output/pdf.txt`

`DFN_raw.txt` is especially useful for inspecting the generated DFN before
backbone filtering. `DFN_aperture_delta.txt` stores aperture changes relative
to the initial DFN, and `mineral_volume_timeseries.csv` stores per-step and
cumulative mineral-volume changes.

## I. Maintained Script Workflows

### Legacy total-injection gypsum workflow

`scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py`
orchestrates the older Song selected 10 cm gypsum precipitation workflow:

1. generate case-specific domain/simulation/file-list inputs;
2. run a precheck to estimate inlet flux and crossing time;
3. run PHREEQC using `V_ref = Q_in * t_injection` and whole-DFN two-wall area;
4. fit the PHREEQC selected output with the double-exponential law;
5. run reactive PT-RTM with `RST_CHEM_MODE=custom_delta_v`;
6. build the final geometry from `DFN_aperture_delta.txt`;
7. run separate pure-transport initial/final BTC cases;
8. write summary, validation, figures, and script snapshots.

### Current manuscript total-injection initial-A/V gypsum workflow

`scripts/run_manuscript_single_particle_segmentation.py` is the current
manuscript workflow. It keeps the same C++ coupling algorithm but changes the
PHREEQC reference system and segmentation protocol:

1. generate file-mode segmented DFNs under
   `Input/DFN_files/manuscript_generated/<RUN_TAG>/seg_n4/`;
2. use `RST_SEGMENTATION_N=4` by default;
3. run precheck to estimate `Q_in`, `V_total = Q_in*t_injection`, and the
   nominal reactive `V_particle`;
4. compute the length-weighted initial mean aperture `b_mean_initial`;
5. run PHREEQC with `V_ref = V_total` and
   `A_ref = V_ref * 2/b_mean_initial`;
6. fit the PHREEQC curve and run reactive PT-RTM with
   `RST_REACTION_DT=100 s` for the current manuscript case;
7. disable optional geometry scaling corrections by setting
   `RST_USE_VP_WIDTH_CORRECTION=0` and
   `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0`;
8. run initial/final BTCs as pure-transport pulse-injection simulations by
   setting all `RST_DELTA_V_*` reaction coefficients to zero;
9. write `summary.csv`, `validation/validation_report.md`, regular figures,
   and paper mechanism figures.

The current manuscript benchmark and sensitivity output folders are named with
the `total_initial_AoverV` tag, for example:

```text
Output/Manuscript_gypsum_single_fracture_total_reference_initial_AoverV_benchmarks_20260606_124500/
Output/Manuscript_dfn3_reaction_dt_sensitivity_total_initial_AoverV_*/
Output/Manuscript_dfn3_particle_number_sensitivity_total_initial_AoverV_*/
```

## J. Calcite-Gypsum Co-Scaling Extension

V6 adds a reduced-order two-mineral chemistry mode:

```text
RST_CHEM_MODE=coscaling_response_surface
```

This mode is configured by an offline PHREEQC response-surface CSV:

```text
RST_COSCALE_TABLE=/absolute/path/to/coscaling_response_surface_params.csv
```

The CSV contains one row per tabulated `R = alkalinity / sulfate` value:

```text
R,calcite_Pinf,calcite_w,calcite_a10,calcite_a2,gypsum_Pinf,gypsum_w,gypsum_a10,gypsum_a2
```

Each mineral uses the same rational cumulative volume law:

```text
F_m(t,R) = Pinf_m(R) *
  [1 - w_m(R)*(1+a10_m(R)*t)^(-1/9)
     - (1-w_m(R))*(1+a2_m(R)*t)^(-1)]
```

Parameter interpolation is performed in `log(R)`. Magnitude parameters
`abs(Pinf)`, `a10`, and `a2` use log-linear interpolation; `w` uses linear
interpolation and is clamped to `[0,1]`. Out-of-range `R` values are clamped to
the nearest tabulated row with a one-time warning.

Particles carry:

- `ca_moles`
- `alkalinity_moles`
- `sulfate_moles`
- `chemistry_R`

For one particle crossing a segment:

```text
dV_calcite = [F_calcite(t_end,R)-F_calcite(t_start,R)] * V_particle/Vref
dV_gypsum  = [F_gypsum(t_end,R)-F_gypsum(t_start,R)] * V_particle/Vref
```

Calcite precipitation consumes one Ca and one alkalinity proxy. Gypsum
precipitation consumes one Ca and one sulfate. If requested precipitation
exceeds particle-level availability, both mineral volume increments are scaled
down by the same limiting factor. Particle mole inventories are clamped to
non-negative values.

The aperture update is unchanged:

```text
dV_total = dV_calcite + dV_gypsum
delta_b = dV_total / (segment_length * thickness * 2)
```

If `RST_CHEM_MODE` is unset, the executable remains in the backward-compatible
`single_mineral` path. If `RST_CHEM_MODE=coscaling_response_surface` is set
without `RST_COSCALE_TABLE`, the code exits with a clear error.

## J. Formal Co-Scaling Workflow

The formal calcite-gypsum dataset is located at:

```text
Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/
```

Key scripts:

- `scripts/generate_calcite_gypsum_coscaling_surface.py`
  - generates PHREEQC input files for the R grid;
  - runs PHREEQC;
  - parses selected outputs;
  - converts mineral transfers to signed volumes;
  - fits rational-law parameters;
  - writes `coscaling_response_surface_params.csv`.
- `scripts/run_calcite_gypsum_coscaling_formal_PT.py`
  - consumes the offline response surface;
  - runs isolated PT cases for selected initial R values;
  - writes mineral-specific segment outputs, time series, diagnostics, and plots.
- `scripts/plot_coscaling_sensitivity_analysis.py`
  - regenerates the response-surface, dynamic-R, 2D DFN, and comparison plots.

The curated paper figure set and Chinese reproduction manual are in:

```text
Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/paper_figure_set/
```

## K. Single-Gypsum Compatibility Path

To use the previous single-mineral gypsum scaling, do not set
`RST_CHEM_MODE=coscaling_response_surface`. The default mode is
`single_mineral`. The previous benchmark script remains:

```bash
python3 scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py
```

That workflow uses `RST_CHEM_MODE=custom_delta_v` and the single reference law:

```text
F_ref(t) = A1*(1-exp(-k1*t)) + A2*(1-exp(-k2*t)) + L*t
```

The per-particle contribution remains:

```text
dV_particle = [F_ref(t_end)-F_ref(t_start)] * V_particle/Vref
```
