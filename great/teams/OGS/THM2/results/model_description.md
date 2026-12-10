# Model description – UFZ, Scenario II, THM2 (Load A), specification v3

GREAT Cell Modelling Specification v3 (09.12.2026), Sections 5, 7.2 and 8.2. Run on 10.12.2026.

| Item | UFZ model |
|---|---|
| Team | UFZ (Helmholtz Centre for Environmental Research, Leipzig) |
| Code, version | OpenGeoSys (OGS) 6.5.9 (Python wheel) |
| Process formulation | `THERMO_HYDRO_MECHANICS`: quasi-static, fully saturated, single-phase thermo-poroelasticity, Biot effective stress, local thermal equilibrium, `equation_balance_type = mass`, no gravity |
| Coupling, solver | Monolithic Newton–Raphson; `PerComponentDeltaX` (NORM2) with absolute tolerances 1e-3 K, 10 Pa, 1e-8 m, 1e-8 m; Eigen SparseLU with scaling; 2–3 iterations per step |
| Dimension | 2D plane strain, unit thickness 1 m; ε_vol = ε_xx + ε_yy |
| Elements | Quadratic triangles (Taylor–Hood): u order 2; p, T order 1; integration order 4 |
| Mesh | 11 889 nodes, 5 804 elements (gmsh); h = 1.5 mm at the centre, 6 mm at r_p = 0.065 m, 2 mm at 0.097 < r ≤ 0.1 m (same mesh as the v2 set) |
| Geometry | Disc R = 0.1 m, no rubber sheath (mesh ring 0.097–0.1 m carries the rock properties); 16 PEE arcs (18°) and 16 DSS arcs (4.5°); θ ccw from +x, PEE 1 at 0° |
| Time stepping | Backward Euler, fixed steps: 10 s (0–2000 s), 1 s (2000–2020 s), 5 s (2020–5600 s); 936 steps |
| Mechanical load | Load A, PEE 1…8 = 10.0, 6.64, 4.46, 1.17, 1.0, 3.82, 7.80, 9.95 MPa, DSS = mean of neighbours; linear ramp 0–1800 s, then held |
| Rock | Spec Table 4: GW E = 26.85 GPa, ν = 0.27, α_B = 0.8, φ = 0.005, ρ_s = 2650, k = 2.58e-19 m², λ_s = 2.5, c_s = 850, α_s = 8e-6; GN E = 83.9 GPa, ν = 0.21, α_B = 0.6, φ = 0.001, ρ_s = 2750, k = 1e-19 m², λ_s = 3.0, c_s = 800, α_s = 7e-6; bulk λ by porosity mixing (Eq. 1) |
| Water | IAPWS-IF97 at p_ref = 9 MPa absolute, fitted 15–300 °C (`simulation/fit_if97.py`): ρ(T, p) = ρ₉(T) (1 + β_p(T) p) with p gauge, c(T), μ(T); errors < 0.02 % (ρ), 0.03 % (c), 0.2 % (μ), 0.3 % (β_p). At 300 °C: ρ = 713 kg/m³, c = 5730 J/(kg K), μ = 8.6e-5 Pa s, β_p = 3.2e-9 1/Pa. β_f = −(1/ρ₉) dρ₉/dT; λ_f = 0.6 W/(m K) |
| Initial conditions | T0 = 300 °C uniform, T_ref = T0; p = 0 (gauge, p_abs = p + 9 MPa); u = 0, no initial stress |
| Boundary conditions | Adiabatic perimeter; p = 0 on the perimeter; normal tractions on PEE/DSS arcs |
| Injection | Nodal mass source at the centre node: Q_m = ρ_in Q2D = 999.1 × 8.333e-9 = 8.326e-6 kg/s per m; linear ramp 2000–2020 s, constant to 5600 s; no pressure limit |
| Inlet heat (spec v3 Eq. 4) | Nodal heat source at the centre node: Q_T = Q_m(t) c_w (T_in − T_w), T_in = 15 °C, c_w = 4189 J/(kg K), T_w = current nodal temperature (Python source term `simulation/st_inlet_v3.py`). The injected mass enters at the resident temperature; Q_T adds the enthalpy difference |
| Run time | ≈ 57 min per case on one core |

**Numerical note.** The Python source term returns Q_T with a zero Jacobian entry. With the exact entry (−Q_m c_w) the OGS 6.5.9 Newton iteration converged only linearly (no convergence within 20 iterations at t = 2001 s); with a zero entry it converges in 2–3 iterations. The term is a fixed-point update inside the Newton loop: Q_m c_w = 0.035 W/(K m), against a conductive stiffness of order λ ≈ 2.5 W/(K m), so the converged solution is unaffected.

## Output files (spec v3 Sect. 8.2, table of output files)
| File | Content |
|---|---|
| `UFZ_<case>_points.csv` | t, T_P0, p_P0, eps_vol_P0, …, T_P270, p_P270, eps_vol_P270; every time step 0–5600 s (937 rows) |
| `UFZ_<case>_inlet.csv` | t, p_in, T_in, Q_ml_min, V_cum_ml at the centre node; every time step |
| `UFZ_<case>_profiles.csv` | t, theta_deg, T, p, eps_vol on r_p = 0.065 m, θ = 0…359° (1°), t = 2000, 2060, 3800, 5600 s |
| `UFZ_<case>_field_t<time>.vtu` | full field at 2000, 2060, 3800, 5600 s: u_magnitude [m], sigma_trace [MPa] (total stress, 3D trace), sigma_eff_trace [MPa], eps_vol [–], p [MPa], q [m/s], T [°C], u [m] |
| `UFZ_THM2_scII_histories.png`, `UFZ_THM2_scII_profiles.png` | overview plots; dotted line: P0 of the spec v2 set (comparison/UFZ) |
| `UFZ_THM2_scII_epsvol_angles.png` | ε_vol on r_p at the snapshot times in both angle conventions: θ (spec) and φ = (−θ − 22.5°) mod 360° (lab schematic, PEE 2 at 0°, clockwise) (`workflow/plot_epsvol_angles_v3.py`) |
| `UFZ_<case>_epsvol_phi.csv` | t, phi_deg (0…359°, 1°), theta_deg, eps_vol: ε_vol profiles in the lab convention for comparison with CAS (periodic linear interpolation of the 1° θ profile) |

Units: t in s, T in °C, p in MPa (gauge, p_abs = p + 9 MPa), strain as fraction (tension positive), Q in ml/min, V in ml.
Probe-circle values: nodal values at the element corner nodes (every 5°), linear interpolation in θ; same rule for T, p and ε_vol.

## Key results (t = 5600 s) and comparison with the spec v2 set
| Case | Spec | p_in [MPa] | min p_in after 2000 s [MPa] | T_in [°C] | T_P0 [°C] | p_P0 [MPa] | ε_vol,P0 [µε] | ε_vol,P90 [µε] | V_cum [ml] |
|---|---|---|---|---|---|---|---|---|---|
| THM2-GW-A-T300 | **v3** | 3.69 | 0.11 | 296.2 | 299.56 | 0.267 | −319 | −164 | 5.983 |
| THM2-GW-A-T300 | v2 | 7.46 | −3.01 | 15.0 | 263.5 | 0.215 | −1086 | −930 | 5.900 |
| THM2-GN-A-T300 | **v3** | 9.44 | 0.30 | 296.8 | 299.54 | 0.689 | −124 | −64 | 5.983 |
| THM2-GN-A-T300 | v2 | 19.93 | −4.48 | 15.0 | 254.8 | 0.682 | −912 | −852 | 5.900 |

## Checks
- Cumulative volume 5.983 ml (spec v3: 5.98 ml with the 20 s ramp).
- Energy balance (adiabatic disc): ∫Q_T dt = −35.3 kJ/m; enthalpy change of the disc 2000→5600 s from the field snapshots −35.8 kJ/m (GW), −35.8 kJ/m (GN); difference 1.6 % / 1.3 % (constant (ρc)_eff at 300 °C used in the check). Upper bound ρ_in c_w V (T0 − T_in) per metre = 35.7 kJ/m.
- Mean disc cooling 0.50 K (GW), 0.52 K (GN); coldest cell 296.9 °C (GW), 297.3 °C (GN).
- Symmetry: P0 = P180 within 1e-4 K and 0.02 µε.
- Before injection (t = 2000 s) ε_vol and T agree with the v2 set; p_P0 differs slightly during the load ramp (water compressibility now included).

## Interpretation
- With the energy-consistent inlet the injected water (6 ml, ≈ 36 kJ/m of cooling capacity) can cool the 300 °C disc by only ≈ 0.5 K on average. The thermal signal at r_p = 0.065 m is 0.45 K, against 36–45 K with the fixed 15 °C inlet of v2.
- Without inlet cooling the water at the inlet stays hot and has a low viscosity, so p_in is about half the v2 value. The negative pressure pulse of v2 (cooling contraction) does not occur; p stays above 0 gauge, i.e. above saturation (8.59 MPa at 300 °C).
- ε_vol after 2000 s changes only by the small poroelastic response (+10 µε at the start of injection); thermal contraction is negligible.
- ε_vol on r_p at 5600 s: maxima at θ = 100.5°/280.5° (φ = 57°/237°), minima at θ = 14.5°/194.5° (φ = 323°/143°); GW −158/−327 µε, GN −62/−127 µε.
- p_in is a point-source value and depends on the element size at the centre (1.5 mm).

## Deviations from the specification
- Isothermal HM controls (HM2-GW-A-T15, HM2-GN-A-T15) were not run; prj files with `python make_THM2_scII_prj_v3.py --T0 15`.
- PEE/DSS arc widths 18°/4.5° are estimates (spec open item).
- Viscosity depends on T only; ρ and c use IF97 at 9 MPa with a linear pressure term for ρ; single phase (no boiling check needed: p ≥ 0 gauge throughout).
