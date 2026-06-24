# ReactiveSoluteTransport

**V8-Manu** is a manuscript-oriented snapshot of a two-dimensional
discrete-fracture-network (DFN) reactive transport code. The model couples
particle-tracking transport, offline PHREEQC reference chemistry, and
aperture-feedback flow updates to study mineral dissolution/precipitation in
fracture networks.

This branch is intended to make the manuscript workflow reproducible: it
contains the C++ solver, Python workflow drivers, generated input decks,
benchmark scripts, selected manuscript outputs, and plotting/post-processing
utilities.

![DFN mechanism overview](local_publish_artifacts/paper_fig_mechanism_overview_vertical.png)

## What This Version Contains

| Path | Contents |
| --- | --- |
| `Code/src/` | C++ source code for DFN geometry, flow, particle transport, chemistry scaling, aperture updates, and output. |
| `Code/Release/ReactiveTransportPart` | Compiled executable used by the current workflow snapshot. |
| `scripts/` | Python drivers for manuscript cases, PHREEQC coupling, sensitivity studies, plotting, and post-processing. |
| `Input/` | DFN, domain, simulation, and chemistry input files used by the V8-Manu runs. |
| `Benchmark/` | Single-fracture gypsum benchmark scripts and analysis utilities. |
| `Manuscript/` | Selected manuscript run packages and figures retained in the branch. |
| `Upload_meso/` | Cluster submission scripts and packaged inputs for running the manuscript campaigns on Meso-style HPC systems. |
| `local_publish_artifacts/` | Paper figures and local publication artifacts included for version documentation. |
| `TECHNICAL_REPORT.md`, `TECHNICAL_REPORT_CN.md` | Detailed technical notes. |
| `PT_DFN_PHREEQC_WORKFLOW_MANUAL_CN.md` | Chinese workflow manual for the DFN particle-tracking and PHREEQC coupling. |

Large raw runtime folders such as `Output/` and `New Output/` are not the
primary source of truth for this GitHub snapshot. They are intentionally kept
separate from the compact code-and-manuscript version.

## Core Model Idea

The transport solver does not call PHREEQC for every particle at every step.
Instead, V8-Manu uses an offline reference-chemistry scaling workflow:

1. A Python driver defines a DFN case, hydraulic forcing, particle schedule, and
   reference water volume.
2. PHREEQC is run offline to generate a cumulative reference mineral-volume
   curve, `F_ref(t)`.
3. The C++ particle-tracking solver scales `F_ref(t)` by each particle's
   represented water volume.
4. Particle mineral-volume changes are accumulated on DFN segments.
5. Segment mineral-volume changes are converted to aperture changes.
6. The network and flow field are rebuilt when aperture/connectivity changes.
7. Final geometry and initial/final breakthrough curves are post-processed for
   manuscript figures.

For gypsum precipitation, the aperture update convention decreases aperture.
For dissolution, it increases aperture.

## Workflow

```mermaid
flowchart TD
    A[Choose DFN geometry and run parameters] --> B[Segment fractures]
    B --> C[Precheck flow and particle transport]
    C --> D[Estimate Q_in, V_particle, crossing time, b_mean_initial]
    D --> E[Build PHREEQC reference system]
    E --> F[Run offline PHREEQC]
    F --> G[Fit reference curve F_ref(t)]
    G --> H[Run reactive particle tracking]
    H --> I[Scale mineral reaction by V_particle / V_ref]
    I --> J[Accumulate mineral volume on DFN segments]
    J --> K[Update aperture and connectivity]
    K --> L{Flow field changed?}
    L -->|yes| M[Rebuild network and recompute flow]
    L -->|no| N[Continue transport]
    M --> N
    N --> O[Final DFN geometry]
    O --> P[Initial/final BTC runs]
    P --> Q[Figures, validation, summaries]
```

## Reference Chemistry Scaling

The main manuscript workflow uses a total-injection reference volume with an
initial local area-to-volume ratio:

```text
V_ref = Q_in * t_injection
A_ref / V_ref = 2 / b_mean_initial
A_ref = V_ref * 2 / b_mean_initial
```

The PHREEQC output is fit as a cumulative mineral-volume law. During particle
tracking, each particle contributes:

```text
dV_particle = [F_ref(t_end) - F_ref(t_start)] * (V_particle / V_ref)
```

The segment aperture update follows the two-wall fracture-area convention:

```text
db = dV_segment / (segment_length * fracture_thickness * 2)
```

V8-Manu also includes an optional calcite-gypsum co-scaling mode in which
offline PHREEQC response surfaces are interpolated by alkalinity/sulfate ratio.

## Quick Start

The repository includes the release executable used for the current snapshot:

```bash
Code/Release/ReactiveTransportPart
```

To rebuild the solver locally:

```bash
cd Code/Release
make clean
make
```

The generated makefile contains machine-specific include and library paths for
Boost, CGAL, SuiteSparse, and related dependencies. If rebuilding on a new
machine, update `Code/Release/makefile` and the generated `subdir.mk` files as
needed.

The main manuscript DFN + PHREEQC workflow can be launched with environment
variables:

```bash
RST_PHREEQC_REFERENCE_MODE=total_initial_aoverv \
RST_PRESSURE_DROP_PA=1500 \
RST_T_INJECTION=1e7 \
RST_T_TOTAL=1e7 \
RST_CA_MMOL_PER_KGW=25 \
RST_S6_MMOL_PER_KGW=25 \
RST_NB_PART=1000000 \
RST_REACTION_DT=25 \
RST_SEGMENTATION_N=2 \
RST_CASES=p16_a2p5 \
python3 scripts/run_manuscript_single_particle_segmentation.py
```

Outputs from new runs are written under `Output/<RUN_TAG>/`.

## Common Manuscript Runs

| Study | Entry script |
| --- | --- |
| Single-fracture gypsum precipitation/dissolution benchmark | `scripts/run_manuscript_single_fracture_total_reference_benchmarks.py` |
| DFN pressure/aperture/BTC manuscript cases | `scripts/run_manuscript_single_particle_segmentation.py` |
| Particle-number sensitivity | `scripts/run_dfn3_particle_number_sensitivity_single_particle.py` |
| Reaction-time-step sensitivity | `scripts/run_dfn3_reaction_dt_sensitivity_single_particle.py` |
| Segmentation sensitivity | `scripts/run_dfn3_segmentation_number_sensitivity_total_initial_aoverv.py` |
| Calcite-gypsum alkalinity-strength cases | `scripts/run_alkalinity_strength_gypsum_calcite_cases.py` |
| Manuscript figure plotting | `scripts/plot_song_selected_paper_mechanism_figures.py`, `scripts/plot_manuscript_pressure_comparison.py`, `scripts/plot_manuscript_pressure_volume_vs_x.py` |

Typical sensitivity controls:

| Environment variable | Role |
| --- | --- |
| `RST_CASES` | Selects DFN geometry case, for example `p9_a1p5`, `p12_a2p0`, or `p16_a2p5`. |
| `RST_PRESSURE_DROP_PA` | Imposed pressure drop for pressure-sensitivity cases. |
| `RST_NB_PART` | Reactive particle count. |
| `RST_REACTION_DT` | Chemistry/geometry update interval. |
| `RST_SEGMENTATION_N` | Number of subsegments per original fracture. |
| `RST_T_INJECTION`, `RST_T_TOTAL` | Injection duration and total simulation time. |
| `RST_CA_MMOL_PER_KGW`, `RST_S6_MMOL_PER_KGW` | Injected calcium and sulfate concentrations for gypsum cases. |
| `RST_BTC_NB_PART` | Particle count for initial/final pure-transport BTC checks. |

## Output Files

New workflow runs usually produce:

| File or folder | Meaning |
| --- | --- |
| `summary.csv` | Case-level parameters, fitted reaction parameters, and key diagnostics. |
| `validation/validation_report.md` | Reference-volume, area-scaling, and reaction-scaling checks. |
| `phreeqc/` | PHREEQC inputs, outputs, selected-output files, and fitted reference curves. |
| `pt_cases/` | Reactive particle-tracking case outputs. |
| `btc_cases/` | Initial and final pure-transport breakthrough-curve checks. |
| `figures/` | Generated manuscript-style figures. |

Selected V8-Manu figures are also retained in `local_publish_artifacts/`.

## Implementation Map

| Source file | Main responsibility |
| --- | --- |
| `Code/src/PERFORM.cpp` | Main simulation driver and chemistry-mode setup. |
| `Code/src/Transport/Transport.cpp` | Particle tracking, reaction time stepping, segment accumulation, and geometry updates. |
| `Code/src/Chemistry/Chemistry.cpp` | Reference mineral-volume laws, particle scaling, and co-scaling response-surface logic. |
| `Code/src/Domain_Definition/NetworkMeshes.cpp` | DFN geometry, network construction, and mesh/connectivity updates. |
| `Code/src/Input_Output/Results.cpp` | DFN, particle, mineral-volume, and diagnostic output writers. |

## Documentation

For the most detailed technical explanation, see:

- `TECHNICAL_REPORT.md`
- `TECHNICAL_REPORT_CN.md`
- `CHEMISTRY_MODULE_EXPLANATION_CN.md`
- `PT_DFN_PHREEQC_WORKFLOW_MANUAL_CN.md`
- `README_CN.md`

## Version Note

This branch is the **V8-Manu** snapshot. It emphasizes manuscript
reproducibility and traceability over repository minimalism, so it includes
selected generated inputs, figures, and packaged run artifacts in addition to
the core solver and workflow scripts.
