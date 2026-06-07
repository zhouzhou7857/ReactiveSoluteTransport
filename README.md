# ReactiveSoluteTransport

ReactiveSoluteTransport is a 2D discrete-fracture-network (DFN) reactive
transport code coupled to offline PHREEQC chemistry. The current core workflow
uses particle tracking for transport, PHREEQC for reference mineral reaction
curves, and aperture updates to feed back on DFN flow.

This README is written as a compact workflow map. It should be enough to draw
the simulation flowchart and to identify where the main parameters enter.

## Core Idea

The code does not call PHREEQC for every particle during transport. Instead:

1. A driver script defines one PHREEQC reference water volume and reactive area.
2. PHREEQC produces a cumulative reference mineral-volume curve, `F_ref(t)`.
3. The C++ particle-tracking solver scales this reference curve by each
   particle's represented water volume.
4. Mineral volume changes are accumulated on DFN segments and converted to
   aperture changes.
5. The flow field is recomputed when aperture/connectivity changes.

For gypsum precipitation, mineral volume change is negative in the aperture
update convention, so aperture decreases. For dissolution it is positive, so
aperture increases.

## Main DFN + PHREEQC Workflow

```mermaid
flowchart TD
    A[Choose DFN geometry and run parameters] --> B[Optionally segment DFN fractures]
    B --> C[Precheck transport run]
    C --> D[Estimate Q_in, V_particle, crossing time, b_mean_initial]
    D --> E[Define PHREEQC reference system]
    E --> F[Run PHREEQC offline]
    F --> G[Fit reference curve F_ref(t)]
    G --> H[Run reactive particle tracking]
    H --> I[For each reaction_dt, compute dV_particle]
    I --> J[Accumulate dV on each DFN segment]
    J --> K[Update aperture: db = dV / (L_seg * thickness * 2)]
    K --> L{Aperture or connectivity changed?}
    L -->|yes| M[Rebuild network and recompute flow]
    L -->|no| N[Continue transport]
    M --> N
    N --> O[Final reacted DFN geometry]
    O --> P[Run initial/final pure-transport BTC cases]
    P --> Q[Write summaries, validation files, figures]
```

The same logic applies to single-mineral gypsum runs and to the optional
calcite-gypsum co-scaling response-surface mode. The difference is how
`F_ref(t)` or `F_m(t,R)` is generated.

## Reference Chemistry

### Single-Mineral Gypsum Path

The main gypsum workflow first generates a PHREEQC curve, then fits it as a
cumulative mineral-volume law:

```text
F_ref(t) = A1 * (1 - exp(-k1*t)) + A2 * (1 - exp(-k2*t)) + L*t
```

or, when selected:

```text
F_ref(t) = Pinf * [1 - w*(1 + a10*t)^(-1/9) - (1-w)*(1 + a2*t)^(-1)]
```

During particle tracking, one particle contributes:

```text
dV_particle = [F_ref(t_end) - F_ref(t_start)] * (V_particle / V_ref)
```

Then segment aperture is updated by:

```text
db = dV_segment / (segment_length * fracture_thickness * 2)
```

The factor `2` is the two-wall fracture area convention.

### Current Manuscript Reference System

The current manuscript-style workflow uses a total-injection reference volume
with an initial local area-to-volume correction:

```text
V_ref = V_total = Q_in * t_injection
A_ref / V_ref = 2 / b_mean_initial
A_ref = V_ref * 2 / b_mean_initial
```

For complex DFNs, `b_mean_initial` is the length-weighted mean initial aperture.
This keeps the PHREEQC reference curve independent of the particle number while
preserving the initial local fracture `A/V` ratio.

Older supported reference choices are:

- total injected water volume with whole-DFN two-wall area;
- single-particle water volume with `A_ref = 2 * V_particle^(2/3)`.

## Parameter Selection

| Parameter | Meaning | How it is chosen in the current workflow |
| --- | --- | --- |
| DFN geometry | Fracture positions and apertures | Selected by `RST_CASES` from the file-mode DFNs, or by `RST_DFN_OVERRIDE`. |
| `RST_SEGMENTATION_N` | Number of subsegments per original fracture | Default is `4` in the manuscript script. Increase it for spatial resolution; lower it for speed. |
| Hydraulic forcing | Pressure drop or target velocity | Use `RST_PRESSURE_DROP_PA` for fixed pressure-drop cases. If absent, the script uses `RST_TARGET_U` and precheck calibration. |
| `Q_in` | Total inlet flow rate | Not prescribed directly. It is estimated by the precheck run from the DFN and hydraulic forcing. |
| `t_injection` | Duration of reactive water injection | Set by `RST_T_INJECTION`. It controls `V_ref = Q_in * t_injection`. |
| `t_total` | Total reactive simulation time | Set by `RST_T_TOTAL`; often equal to `t_injection` for continuous injection studies. |
| `nb_part` | Number of reactive transport particles | Set by `RST_NB_PART`. Larger values reduce particle-sampling noise but cost more. |
| `V_particle` | Water volume represented by one particle | Computed from `Q_in` and particle injection time share, approximately `Q_in * t_injection / (nb_part - 1)` for finite injection. |
| `V_ref` | PHREEQC reference water volume | Current manuscript mode uses `Q_in * t_injection`. |
| `A_ref` | PHREEQC reference reactive surface area | Current manuscript mode uses `V_ref * 2 / b_mean_initial`. |
| `reaction_dt` | Operator-splitting interval for chemistry/geometry updates | Set by `RST_REACTION_DT`; if absent, the manuscript script uses about `crossing_time / 100`, with a minimum of `1 s`. |
| Ca and sulfate | Injected solution chemistry | Set by `RST_CA_MMOL_PER_KGW` and `RST_S6_MMOL_PER_KGW`; PHREEQC converts this to the reference reaction curve. |
| Gypsum kinetic law | PHREEQC precipitation/dissolution law | In the current script, `k_p = 1e-7 mol m^-2 s^-1` and reaction order `2` are written into the PHREEQC input. |
| Fracture thickness | Out-of-plane width in the 2D-to-volume conversion | Written to the simulation file; current scripts use `1.0 m` unless changed. |
| BTC particle count | Particles for initial/final pure-transport checks | Set by `RST_BTC_NB_PART`; can be lower than reactive `nb_part` for cheaper BTC runs. |
| Optional local geometry factors | Extra scaling terms for diffusion height or particle width | `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR` and `RST_USE_VP_WIDTH_CORRECTION`; current main manuscript runs keep them off. |

Recommended starting point for sensitivity studies:

```bash
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_PRESSURE_DROP_PA=100 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=50 \
RST_S6_MMOL_PER_KGW=50 \
RST_NB_PART=1000000 \
RST_REACTION_DT=100 \
RST_SEGMENTATION_N=4 \
RST_CASES=p16_a2p5 \
python3 scripts/run_manuscript_single_particle_segmentation.py
```

Change one group of parameters at a time:

- particle-number sensitivity: vary `RST_NB_PART`;
- reaction-time-step sensitivity: vary `RST_REACTION_DT`;
- geometry-resolution sensitivity: vary `RST_SEGMENTATION_N`;
- hydraulic sensitivity: vary `RST_PRESSURE_DROP_PA`;
- chemical-strength sensitivity: vary `RST_CA_MMOL_PER_KGW` and
  `RST_S6_MMOL_PER_KGW`.

## Calcite-Gypsum Co-Scaling Mode

The optional two-mineral mode reads an offline PHREEQC response surface:

```text
F_calcite(t, R)
F_gypsum(t, R)
R = alkalinity / sulfate
```

Enable it with:

```bash
export RST_CHEM_MODE=coscaling_response_surface
export RST_COSCALE_TABLE=/absolute/path/to/coscaling_response_surface_params.csv
export RST_INIT_CA_MOL_PER_M3=150
export RST_INIT_SO4_MOL_PER_M3=150
export RST_INIT_ALK_MOL_PER_M3=<R*150>
export RST_CALCITE_MOLAR_VOLUME=3.69e-5
export RST_GYPSUM_MOLAR_VOLUME=7.39e-5
```

The particle carries Ca, alkalinity, and sulfate inventories. The code
interpolates response-surface parameters in `R`, computes calcite and gypsum
volume changes, sums them, and applies the same segment aperture update.

## Important Files

| File | Role |
| --- | --- |
| `Code/src/PERFORM.cpp` | Main simulation driver: reads inputs, configures chemistry mode, runs flow/transport. |
| `Code/src/Transport/Transport.cpp` | Particle tracking, reaction time stepping, segment volume accumulation, geometry update. |
| `Code/src/Chemistry/Chemistry.cpp` | Reference mineral-volume laws, particle scaling, co-scaling response-surface logic. |
| `Code/src/Input_Output/Results.cpp` | Output writing for DFN, particles, and diagnostics. |
| `scripts/run_manuscript_single_particle_segmentation.py` | Main DFN + PHREEQC manuscript workflow. |
| `scripts/run_dfn3_particle_number_sensitivity_single_particle.py` | Particle-number sensitivity wrapper. |
| `scripts/run_dfn3_reaction_dt_sensitivity_single_particle.py` | Reaction-time-step sensitivity wrapper. |
| `scripts/run_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py` | Segmentation sensitivity wrapper. |
| `TECHNICAL_REPORT_CN.md` | Detailed Chinese technical workflow and implementation notes. |
| `README_CN.md` | Chinese overview and operational notes. |

## Outputs Used For Analysis

The main run writes generated inputs and results under `Output/<RUN_TAG>/`.
Typical useful files are:

- `summary.csv`: case-level parameters and fitted reaction parameters;
- `validation/validation_report.md`: reference volume, area, and scaling checks;
- `phreeqc/`: PHREEQC input/output and fitted `F_ref(t)` data;
- `pt_cases/`: reactive particle-tracking outputs;
- `btc_cases/`: initial and final pure-transport breakthrough curves;
- `figures/`: standard and mechanism figures.

Large benchmark folders, generated `Input/` files, `Output/` files, and paper
figures are intentionally not required for the core GitHub code snapshot.

## Minimal Flowchart Checklist

To draw the workflow diagram, include these blocks:

1. Input DFN/domain/simulation parameters.
2. DFN segmentation.
3. Precheck flow and transport diagnostics.
4. Reference-system construction: `Q_in`, `V_ref`, `A_ref`.
5. Offline PHREEQC run.
6. Fit `F_ref(t)`.
7. Reactive particle tracking.
8. Particle-volume scaling: `V_particle/V_ref`.
9. Segment mineral-volume accumulation.
10. Aperture update and flow recomputation.
11. Final DFN geometry.
12. Initial/final BTC comparison and validation outputs.

