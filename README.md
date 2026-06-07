# ReactiveSoluteTransport (V6)

ReactiveSoluteTransport is a 2D DFN-based reactive solute transport code.
The current V6 branch keeps the original single-mineral gypsum scaling workflow
and adds an offline-response-surface calcite-gypsum co-scaling mode.

## What This Version Is Best For

- Supersaturated Ca-SO4 water in gypsum fractures.
- Calcite-gypsum co-scaling from supersaturated Ca-SO4-alkalinity water.
- Precipitation-driven aperture reduction and flow redistribution.
- Cases where chemistry can be represented by a reference cumulative mineral-volume curve from PHREEQC.
- Cases where two-mineral chemistry can be represented by offline PHREEQC response surfaces `F_calcite(t,R)` and `F_gypsum(t,R)`, with `R = alkalinity / sulfate`.

## Core Chemistry Mechanism (Simple)

This version uses one shared reference reaction curve, then scales it for each
particle by the representative injected volume. The executable does not decide
how the PHREEQC reference system is defined; that choice is made by the driver
script that generates the PHREEQC input and the simulation `Vref`.

1. Build a reference cumulative curve from PHREEQC: `F_ref(t)`.

   The current gypsum precipitation workflows fit PHREEQC selected output with
   a double-exponential cumulative volume law:

   ```text
   F_ref(t) = A1*(1-exp(-k1*t)) + A2*(1-exp(-k2*t)) + L*t
   ```

   `rational_precipitation` is also available when rational-law parameters are
   already known.

2. For a transport step from `t_start` to `t_end`, compute:

```text
DeltaV_ref = F_ref(t_end) - F_ref(t_start)
```

3. Scale to each particle volume:

```text
DeltaV_particle = DeltaV_ref * (V_particle / V_ref)
```

4. Convert `DeltaV_particle` to aperture change and update DFN.

For gypsum precipitation, `DeltaV` is negative (mineral accumulates in fracture void space), so aperture decreases over time.

Three gypsum reference-system choices are currently documented:

- legacy total-injection workflow:
  `V_ref = Q_in * t_injection`, and PHREEQC surface area is the active DFN
  two-wall fracture area;
- historical single-particle workflow:
  `V_ref = V_particle`, and PHREEQC surface area is
  `A_ref = A_particle = 2 * V_particle^(2/3)`;
- current manuscript total-injection initial-A/V workflow:
  `V_ref = V_total = Q_in * t_injection`, and PHREEQC surface area is
  `A_ref = V_ref * 2 / b_mean_initial`, where `b_mean_initial` is the
  length-weighted mean initial aperture. This preserves the initial local
  fracture area-to-water-volume ratio while keeping PHREEQC independent of
  particle number.

The PT algorithm is unchanged in all cases. Only the PHREEQC reference system,
`F_ref(t)`, and `V_ref` differ.

## Calcite-Gypsum Co-Scaling Mode

V6 adds a reduced-order two-mineral mode selected at runtime:

```bash
export RST_CHEM_MODE=coscaling_response_surface
export RST_COSCALE_TABLE=/absolute/path/to/coscaling_response_surface_params.csv
export RST_INIT_CA_MOL_PER_M3=150
export RST_INIT_SO4_MOL_PER_M3=150
export RST_INIT_ALK_MOL_PER_M3=<R*150>
export RST_CALCITE_MOLAR_VOLUME=3.69e-5
export RST_GYPSUM_MOLAR_VOLUME=7.39e-5
```

The response-surface CSV has the header:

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

The PT code interpolates parameters in `log(R)`. It uses log-linear
interpolation for `abs(Pinf)`, `a10`, and `a2`, and linear interpolation for
`w`. Particles carry Ca, alkalinity, sulfate, and current `R`; calcite consumes
Ca + alkalinity, gypsum consumes Ca + sulfate. Segment aperture is still updated
only from total mineral volume:

```text
dV_total = dV_calcite + dV_gypsum
db = dV_total / (segment_length * thickness * 2)
```

No online PHREEQC calls are made during PT.

## Formal Co-Scaling Benchmark

The current formal calcite-gypsum benchmark is stored under:

```text
Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/
```

Important files:

- `coscaling_response_surface_params.csv`: fitted offline response surface.
- `run_phreeqc_response_surface.sh`: reruns the PHREEQC response-surface workflow.
- `PT_runs/results_PT_coscaling_formal_20260507_183857/`: formal PT runs for `R = 0.010, 0.129, 0.359, 1.000`.
- `PT_runs/results_PT_coscaling_formal_20260507_183857/run_all_coscaling_PT_cases.sh`: reruns the PT cases.
- `paper_figure_set/`: curated paper figures and a Chinese reproduction manual.

To regenerate analysis plots:

```bash
python3 scripts/plot_coscaling_sensitivity_analysis.py \
  --response-root Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342 \
  --pt-root Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/PT_runs/results_PT_coscaling_formal_20260507_183857 \
  --output-dir Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/PT_runs/results_PT_coscaling_formal_20260507_183857/analysis_figures
```

## Single-Gypsum Fallback

Backward compatibility is preserved. If `RST_CHEM_MODE` is unset, the executable
uses `single_mineral`. To force the previous single-mineral path:

```bash
unset RST_CHEM_MODE
unset RST_COSCALE_TABLE
export RST_CHEM_MODE=single_mineral
```

For the previous gypsum-only PHREEQC-fitted workflow, use:

```bash
python3 scripts/run_song_selected_total_injection_precipitation_u1e6_np1e6.py
```

That workflow normally runs `RST_CHEM_MODE=custom_delta_v`, using one reference
gypsum curve `F_ref(t)` and scaling each particle by `V_particle / V_ref`.
It uses the legacy total-injection reference volume and whole-DFN reactive area.

For the current manuscript gypsum workflow, use:

```bash
RST_RUN_TAG=Manuscript_total_initial_AoverV_seg_n4_rdt100_YYYYMMDD_HHMMSS \
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_PRESSURE_DROP_PA=100 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=150 \
RST_S6_MMOL_PER_KGW=150 \
RST_NB_PART=1000000 \
RST_REACTION_DT=100 \
RST_SEGMENTATION_N=4 \
python3 scripts/run_manuscript_single_particle_segmentation.py
```

This workflow regenerates `n=4` segmented input DFNs, runs precheck,
generates a PHREEQC system using the total injected reference water volume and
the initial fracture geometry ratio
(`V_ref = Q_in*t_injection`, `A_ref = V_ref*2/b_mean_initial`), fits the gypsum
cumulative curve, runs reactive PT-RTM, then runs separate pure-transport
initial/final BTC calculations.

## Main Workflow

1. Read domain/simulation/DFN inputs.
2. Build or load the DFN; the manuscript workflow first creates `n=4`
   segmented file-mode DFNs.
3. Run precheck to estimate inlet flux, particle volume, and velocity.
4. Run PHREEQC and fit the cumulative mineral-volume function.
5. Run reactive particle transport with `reaction_dt`.
6. Couple chemistry volume change to aperture update and recompute flow when
   geometry changes.
7. Run separate initial/final pure-transport BTC simulations.
8. Export summaries, validation files, BTCs, particle snapshots, DFN evolution,
   and paper figures.

## Latest Benchmark Result Folders

The latest manuscript total-injection initial-A/V gypsum benchmark folders in
`Output` are:

`Output/Manuscript_gypsum_single_fracture_total_reference_initial_AoverV_benchmarks_20260606_124500/`

The current DFN sensitivity reruns use the same reference-system algorithm and
store their results under folders beginning with:

`Output/Manuscript_dfn3_reaction_dt_sensitivity_total_initial_AoverV_`

`Output/Manuscript_dfn3_particle_number_sensitivity_total_initial_AoverV_`

These folders include summaries, validation reports, fitted PHREEQC curves,
initial/final BTCs, paper mechanism figures, and archived script snapshots.

The older single-gypsum total-injection benchmark folder is:

`Output/benchmark_gypsum_single_fracture_10cm_ap5mm_total_injection_reference_volume_precipitation_20260426_174012/`

The latest calcite-gypsum co-scaling benchmark folder is:

`Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/`

## Source Code Entry Points

- `Code/src/PERFORM.cpp`
- `Code/src/Transport/Transport.cpp`
- `Code/src/Chemistry/Chemistry.cpp`
- `Code/src/Input_Output/Parameters.cpp`
