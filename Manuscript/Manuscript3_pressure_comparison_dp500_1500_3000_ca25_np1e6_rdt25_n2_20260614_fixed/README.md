# Manuscript3 pressure comparison

This comparison repeats the Manuscript2 pressure-comparison workflow with the Manuscript3 baseline settings.

Base settings:
- Cases: DFN 1 `p9_a1p5`, DFN 2 `p12_a2p0`, DFN 3 `p16_a2p5`
- Pressure drops: `500 Pa`, `1500 Pa`, `3000 Pa`
- Ca/SO4: `25 mmol/kgw`
- Particle count: `np = 1e6`
- Reaction time step: `25 s`
- Segmentation number: `n = 2`
- Injection duration: `1e7 s`
- PHREEQC reference mode: `total_initial_aoverv`
- Reaction area: total DFN reference area from the initial local A/V correction
- Initial and final BTCs are included for each pressure.

Source runs:
- `500 Pa`: `Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp500_np1e6_rdt25_n2_20260614_fixed`
- `1500 Pa`: `Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp1500_np1e6_rdt25_n2_20260614_fixed`
- `3000 Pa`: `Output/Manuscript3_dfn_flow_aperture_btc_ca25_dp3000_np1e6_rdt25_n2_20260614_fixed`

Main outputs:
- `figures/paper_fig_pressure_comparison_vertical.png`
- `figures/paper_fig_pressure_comparison_vertical.pdf`
- `figures/paper_fig_pressure_comparison_vertical_cdf.png`
- `figures/paper_fig_pressure_comparison_vertical_cdf.pdf`
- `figures/paper_fig_cumulative_volume_vs_x_pressure_panels.png`
- `figures/paper_fig_cumulative_volume_vs_x_pressure_panels.pdf`
- `figures/pressure_comparison_summary.csv`
- `figures/pressure_cumulative_volume_vs_x_profiles.csv`
