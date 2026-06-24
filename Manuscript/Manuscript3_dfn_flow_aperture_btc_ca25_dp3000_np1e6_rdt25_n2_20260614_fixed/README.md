# Song selected 10 cm precipitation workflow

Run folder: `/storage/simple/users/zhouw/work_reactive_transport_dfn/Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp3000_np1e6_rdt25_n2_20260614_fixed`

For each geometry, the domain pressure drop is fixed at `3000` Pa. The PHREEQC water mass is `V_ref * 1000 kg/m3`.

PHREEQC reference mode: `total_initial_aoverv`

This manuscript run uses a total-injection PHREEQC reference system with the initial local aperture-ratio correction:

`V_ref = V_total = Q_in * t_injection`

`A_ref = V_ref * 2 / b_mean_initial`

For complex DFNs, `b_mean_initial` is the initial length-weighted mean aperture of the selected DFN geometry. Particle tracking applies:

`dV_particle = [F_ref(t_end) - F_ref(t_start)] * (V_particle / V_ref)`

This keeps the chemistry independent of `nb_part`; particles only provide transport quadrature and water-volume weights.


`F_ref(t)` is fitted as:

`F_ref(t) = A1*(1-exp(-k1*t)) + A2*(1-exp(-k2*t))`

For precipitation, `A1` and `A2` are negative. Here `V_ref` is the total injected reference water volume, so each particle carries only its volume weight.

PHREEQC initial concentrations:

- `Ca = 25 mmol/kgw`
- `S(6) = 25 mmol/kgw`

Assumptions:

- Out-of-plane fracture thickness is `1.0` m, matching the existing Song simulation input convention.
- Reactive area uses the initial local geometry ratio, `A_ref/V_ref = 2/b_mean_initial`.
- PHREEQC is generated once per geometry for the selected reference water volume and reference area.
- Input DFNs are segmented with `segmentation_n = 2`.
- `RST_USE_VP_WIDTH_CORRECTION=0`.
- `RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR=0`.
- Large-particle runs can reduce memory by setting:
  - `RST_RECORD_PARTICLE_POSITIONS=0` to skip full `particle_positions_t*.csv` snapshots.
  - `RST_RECORD_INITIAL_PARTICLE_POSITIONS=0` to skip the initial-position map.
  - `RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS=0` to skip full final particle chemistry snapshots.
  - `RST_STREAM_PARTICLE_POSITIONS=1`, `RST_PARTICLE_SNAPSHOT_STRIDE`, and `RST_PARTICLE_SNAPSHOT_MAX_ROWS` to write sampled position snapshots directly to disk.
  - `RST_RECORD_PARTICLE_HISTORIES=0`, `RST_USE_PROJECTION_CACHE=0`, and `RST_RECORD_SEGMENT_TIMES=0` to avoid path-history, projection-cache, and per-segment travel-time growth in very large runs.
  - `RST_ACTIVE_ONLY_PARTICLES=1` to store only injected/active particles instead of allocating the full `nb_part` particle array.
  - `RST_RTM_STORE_ARRIVAL_TIMES=0` to avoid storing RTM arrival-time maps when only final geometry and separate BTC outputs are needed.

Main outputs:

- `phreeqc/`: PHREEQC pqi/pqo/selected output and fit coefficients.
- `pt_cases/`: reactive particle tracking outputs, including `mineral_volume_timeseries.csv`.
- `btc_cases/`: pure transport BTC runs for initial and final geometries.
- `figures/`: PHREEQC curves, aperture evolution, precipitated volume, and BTC CDF/PDF plots.
- `figures/fig_aperture_distribution_<case>.png`: initial/final DFN aperture distribution comparison for each geometry.
- `figures/fig_btc_initial_vs_final_geometry_cdf_pdf_<case>.png`: pulse-injection initial/final BTC comparison for each geometry.
- `summary.csv`: case-level metrics.
- `validation/`: V_ref, PHREEQC water, particle scaling, and correction checks.

BTC runs:

- Pure transport only, with no reaction and no aperture update.
- All particles are injected at `t=0` (`t_injection = 0`) to produce pulse-injection CDF/PDF curves.
- BTC sampling uses `nb_part = 1000000`; this can be fixed independently from the reactive `nb_part` with `RST_BTC_NB_PART`.
