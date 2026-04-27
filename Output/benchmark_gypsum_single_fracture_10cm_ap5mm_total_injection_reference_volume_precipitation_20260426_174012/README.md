# results_total_injection_reference_volume_precipitation_20260426_174012

## What changed relative to the old workflow
- The previous benchmark represented gypsum dissolution.
- This rerun represents kinetic gypsum precipitation from supersaturated Ca-SO4 water.
- It uses one total-injection reference system per crossing-time case.
- `V_ref` is the total injected solution volume computed from the PT inlet condition and injection duration.
- `A_ref` is fixed to the physical two-wall fracture area `2 * 10 cm * 10 cm = 200 cm^2`.
- PHREEQC water volume is set to `V_ref`, not to per-particle `V_particle`.
- Supersaturated solution is `Ca=30 mmol/kgw`, `S(6)=30 mmol/kgw`.
- Precipitation kinetics use `rate = -kp*A*(SR-1)^n`, `A=0.02 m2`, `kp=1e-07 mol/m2/s`, `n=2`.
- PT chemistry uses `dV_particle = [F_ref(t_end) - F_ref(t_start)] * (V_particle / V_ref)`.
- `F_ref(t)` is negative for precipitation, so the existing aperture update decreases aperture without changing the geometry formula.

## Folder contents
- `copied_original_inputs/`: copies of the original benchmark inputs and scripts used for comparison.
- `new_inputs/`: regenerated PT input files for this rerun.
- `phreeqc/`: regenerated PHREEQC inputs, raw outputs, extracted curves, and fitted coefficients.
- `pt_cases/`: PT logs and raw outputs for all segment-count cases.
- `figures/`: final plots for the rerun and old-vs-new comparison.
- `figures/crossing_time_mechanism_n100.csv`: data behind the crossing-time mechanism plot.
- `validation/`: validation summary and formula checks.
- `scripts_snapshot/`: copies of the active benchmark script and chemistry-relevant source files.

## Active chemistry law
- PHREEQC simulates kinetic gypsum precipitation from supersaturated water.
- PHREEQC empirical rate is `rate = -kp * A * (SR - 1)^n` when `SR > 1`.
- The PHREEQC cumulative precipitated volume is fitted by the rational form:
- `F_ref(t)=Pinf*[1-w*(1+a10*t)^(-1/9)-(1-w)*(1+a2*t)^(-1)]`.
- `Pinf` is stored as a signed mineral-volume change. It is negative here because precipitation reduces aperture.
- PT applies the fitted law as `dV_particle = [F_ref(t_end)-F_ref(t_start)] * (V_particle/V_ref)`.

## Figure guide
- `fig_f_ref_curves.png`: signed PHREEQC reference curves for each crossing-time case.
- `fig_f_ref_fit_check.png`: PHREEQC data versus rational fitted `F_ref(t)`.
- `fig_aperture_profile_n100.png`: final aperture profile along the 10 cm fracture for `n=100`.
- `fig_aperture_evolution_n100.png`: mean and minimum aperture evolution for `n=100`.
- `fig_total_precipitated_volume_n100.png`: accumulated precipitated gypsum volume over simulation time.
- `fig_crossing_time_mechanism_n100.png`: explains the non-monotonic maximum aperture reduction by comparing `V_inj`, local precipitation completion, and their product.

## Crossing-time mechanism
- `V_inj = Q_in * t_injection` decreases as `t_cross` increases because the inlet velocity decreases.
- `eta_seg = P(t_cross/100) / Pinf` is the inlet-segment precipitation completion for the `n=100` aperture profile.
- `V_inj * eta_seg` is a local precipitation proxy. It peaks at `t_cross = 1e4 s`, matching the largest local aperture reduction.

## Reference-system summary
### t_cross = 1e+02 s
- `u_inlet = 1.000000000000e-03 m/s`
- `Q_in = 5.000000000000e-07 m^3/s`
- `t_injection = 1.000000000000e+05 s`
- `V_ref = 5.000000000000e-02 m^3`
- `A_ref = 2.000000000000e-02 m^2 = 200.000000 cm^2`
- `Maximum Ca/S-limited gypsum precipitate = 1.108500000000e-04 m^3`
- `Maximum Ca/S-limited gypsum moles = 1.500000000000e+00 mol`
- `Fit: Pinf = -1.665388462678e-07 m^3, w = 1.815201699133e-03, a10 = 8.830878875701e-04 s^-1, a2 = 1.620290535173e-06 s^-1`
### t_cross = 1e+03 s
- `u_inlet = 1.000000000000e-04 m/s`
- `Q_in = 5.000000000000e-08 m^3/s`
- `t_injection = 1.000000000000e+05 s`
- `V_ref = 5.000000000000e-03 m^3`
- `A_ref = 2.000000000000e-02 m^2 = 200.000000 cm^2`
- `Maximum Ca/S-limited gypsum precipitate = 1.108500000000e-05 m^3`
- `Maximum Ca/S-limited gypsum moles = 1.500000000000e-01 mol`
- `Fit: Pinf = -1.659725100123e-07 m^3, w = 1.817167066739e-03, a10 = 8.843230536601e-04 s^-1, a2 = 1.625109913780e-06 s^-1`
### t_cross = 1e+04 s
- `u_inlet = 1.000000000000e-05 m/s`
- `Q_in = 5.000000000000e-09 m^3/s`
- `t_injection = 1.000000000000e+05 s`
- `V_ref = 5.000000000000e-04 m^3`
- `A_ref = 2.000000000000e-02 m^2 = 200.000000 cm^2`
- `Maximum Ca/S-limited gypsum precipitate = 1.108500000000e-06 m^3`
- `Maximum Ca/S-limited gypsum moles = 1.500000000000e-02 mol`
- `Fit: Pinf = -1.631820776204e-07 m^3, w = 1.814521332983e-03, a10 = 8.756175170958e-04 s^-1, a2 = 1.647465950977e-06 s^-1`
### t_cross = 1e+05 s
- `u_inlet = 1.000000000000e-06 m/s`
- `Q_in = 5.000000000000e-10 m^3/s`
- `t_injection = 1.000000000000e+05 s`
- `V_ref = 5.000000000000e-05 m^3`
- `A_ref = 2.000000000000e-02 m^2 = 200.000000 cm^2`
- `Maximum Ca/S-limited gypsum precipitate = 1.108500000000e-07 m^3`
- `Maximum Ca/S-limited gypsum moles = 1.500000000000e-03 mol`
- `Fit: Pinf = -5.308944290345e-08 m^3, w = 3.150140268984e-05, a10 = 3.095496935139e-03 s^-1, a2 = 5.317655853068e-06 s^-1`

## n=100 final results
### t_cross = 1e+02 s
- `mineral_volume_change = -2.974685600000e-11 m^3`
- `precipitated_volume = 2.974685600000e-11 m^3`
- `min_delta_aperture = -1.495140000000e-06 mm`
- `mean_delta_aperture = -1.487342800000e-06 mm`
### t_cross = 1e+03 s
- `mineral_volume_change = -2.879071600000e-10 m^3`
- `precipitated_volume = 2.879071600000e-10 m^3`
- `min_delta_aperture = -1.493740000000e-05 mm`
- `mean_delta_aperture = -1.439535800000e-05 mm`
### t_cross = 1e+04 s
- `mineral_volume_change = -2.574482400000e-09 m^3`
- `precipitated_volume = 2.574482400000e-09 m^3`
- `min_delta_aperture = -1.479090000000e-04 mm`
- `mean_delta_aperture = -1.287241200000e-04 mm`
### t_cross = 1e+05 s
- `mineral_volume_change = -1.060992594000e-08 m^3`
- `precipitated_volume = 1.060992594000e-08 m^3`
- `min_delta_aperture = -1.405200000000e-03 mm`
- `mean_delta_aperture = -5.304962970000e-04 mm`
