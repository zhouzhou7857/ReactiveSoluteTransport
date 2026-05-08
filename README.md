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

This version uses one shared reference reaction curve, then scales it for each particle by the representative injected volume.

1. Build a reference cumulative curve from PHREEQC: `F_ref(t)`.
We used an empirical equation (Rosenberg et al, 2011) that was fitted by a two-stage ational curve : P(t)=P∞​[1−w(1+τ10​t​)−1/9−(1−w)(1+τ2​t​)−1])
In PHREEQC, V_ref is set as the total volume of injection fluid. Surface reaction area is set as the surface area of fracture.

3. For a transport step from `t_start` to `t_end`, compute:

```text
DeltaV_ref = F_ref(t_end) - F_ref(t_start)
```

3. Scale to each particle volume:

```text
DeltaV_particle = DeltaV_ref * (V_particle / V_ref)
```

4. Convert `DeltaV_particle` to aperture change and update DFN.

For gypsum precipitation, `DeltaV` is negative (mineral accumulates in fracture void space), so aperture decreases over time.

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

## Main Workflow

1. Read domain/simulation/DFN inputs.
2. Build DFN and solve flow. (Pre-processes)
3. Run PHREEQC model, get the cumulative volume function.
4. Run particle transport.
5. Couple chemistry volume change to aperture update.
6. Recompute flow after geometry evolution.
7. Export BTC, particle snapshots, and DFN evolution.

## Latest Benchmark Result Folders

The latest single-gypsum benchmark case folder in `Output` is:

`Output/benchmark_gypsum_single_fracture_10cm_ap5mm_total_injection_reference_volume_precipitation_20260426_174012/`

This folder includes case index, summaries, validation report, fitted PHREEQC curves, and archived script snapshots.

The latest calcite-gypsum co-scaling benchmark folder is:

`Output/Benchmark/calcite_gypsum_coscaling_formal_20260507_182342/`

## Source Code Entry Points

- `Code/src/PERFORM.cpp`
- `Code/src/Transport/Transport.cpp`
- `Code/src/Chemistry/Chemistry.cpp`
- `Code/src/Input_Output/Parameters.cpp`
