# Model description – UFZ, Scenario II, THM3a and THM3b (Greywacke, Load A), specification v3

GREAT Cell Modelling Specification v3 (09.12.2026). Run on 10.12.2026 with OGS 6.5.9.
Everything not listed here is identical to the THM2 model of `SCII/THM2` (see its `results/model_description.md`):
schedule (load ramp 0–1800 s, injection ramp 2000–2020 s, Q_m = 8.326e-6 kg/s per m), IAPWS-IF97 water at 9 MPa,
inlet heat source Q_T = Q_m c_w (T_in − T_w), rock parameters, PEE/DSS loads, time steps (936), solver settings.

| Item | THM3a | THM3b |
|---|---|---|
| Fracture (spec v3 Table 3) | full, x ∈ (−0.094, 0.094) m, y = 0 | half, x ∈ (0, 0.04) m, y = 0 |
| Mesh (`make_great_cell_mesh_frac.py`) | 16 369 nodes, 8 024 quadratic triangles (1 528 in the zone) | 11 257 nodes, 5 468 triangles (332 in the zone) |
| Injection | centre node (0, 0), inside the fracture zone | centre node (0, 0) = fracture end inside the zone |
| Run time (1 core, both cases in parallel) | ≈ 80 min | ≈ 55 min |

## Fracture representation (equivalent continuum)
OGS 6.5.9 has no lower-dimensional (LIE) fracture for the THERMO_HYDRO_MECHANICS process, so the fracture is a zone of
width a = 1 mm (MaterialIDs 1, element size 1 mm along the fracture, 0.5 mm at the injection point):
- **Mechanics:** `LinearElasticOrthotropic` with normal modulus E_n = k_n a = 0.1 GPa and shear modulus G = k_t a = 0.05 GPa
  (k_n = 100 GPa/m, k_t = 50 GPa/m, spec v3 Table 6), tangential modulus E_t = E_rock, Poisson ratios 0 in the x–y and
  y–z planes. The normal compliance of the zone equals the LIE contact compliance 1/k_n.
- **Hydraulics:** static aperture w = w_ini = 1e-6 m (spec v3 Table 6), cubic law smeared over the zone:
  k_xx = k_m + (w/a)(w²/12 − k_m) = 8.36e-17 m² along the fracture, k_yy = k_m = 2.58e-19 m².
  `EmbeddedFracturePermeability` (aperture following the normal strain) was tested but cannot be used: the THM process
  of OGS 6.5.9 does not pass the strain to the permeability ("std::get: wrong index for variant").
- Biot coefficient 1 in the zone; porosity, solid and thermal properties of the rock. No propagation (static fracture;
  spec v3: high G_c suppresses fracturing). No pressure condition at the fracture ends (spec v3).

## Output conventions
- Probe circle: nodes inside the fracture zone (|y| ≤ 0.5 mm) are excluded; T, p and ε_vol at P0/P180 (THM3a) are
  interpolated across the zone from the rock nodes at ±1.5° (±1.7 mm from the fracture). In THM3a ε_vol jumps across
  the fracture at P0 (−262 µε below, −133 µε above at 2000 s; P180 mirrored), so the reported P0/P180 strain (−197 µε)
  is the mean of the two sides and depends on this rule. The zone itself shows ε_vol ≈ −0.03 (closure of the soft zone).
- New file `UFZ_<case>_fracture.csv`: t, x, T, p, sigma_eff_n (effective normal stress on the fracture, MPa, tension
  positive) along y = 0 at 2000, 2060, 3800, 5600 s. Values at the two end nodes of the zone are extrapolation
  artefacts (stress concentration at the zone corners).

## Key results (t = 5600 s; THM2 v3 intact disc for comparison)
| Case | p_in [MPa] | T_in [°C] | T_P0 [°C] | p_P0 / p_P90 / p_P180 [MPa] | ε_vol P0 / P90 / P180 / P270 [µε] |
|---|---|---|---|---|---|
| THM2 (intact) | 3.69 | 296.2 | 299.56 | 0.267 / 0.267 / 0.267 | −319 / −164 / −319 / −164 |
| THM3a | 0.66 | 295.4 | 299.56 | 0.334 / 0.127 / 0.334 | −203 / −172 / −203 / −172 |
| THM3b | 1.58 | 295.4 | 299.56 | 0.430 / 0.237 / 0.188 | −318 / −166 / −322 / −165 |

- **Pressure:** the fracture lowers the inlet pressure (factor 5.6 for THM3a, 2.3 for THM3b) and spreads the pressure
  along it: on the probe circle p is highest in the fracture direction (THM3a: P0 = P180; THM3b: P0) and lowest across it.
  Steady state is reached at about 2185 s (THM3a) and 2095 s (THM3b) (95 % of the final p_in).
- **Temperature:** as for THM2, the energy-consistent inlet limits the cooling; T on the probe circle drops by 0.44 K and
  is uniform. The inlet node cools to 295.4 °C; the cooling along the fracture is ≈ 1 K at 20 mm (THM3b).
- **Strain:** THM3a changes the Load A pattern strongly: the soft fracture shields the load along y = 0, the most
  compressive points move to θ ≈ 30° and 210° (−290 µε), and ε_vol jumps across the fracture at P0/P180. THM3b changes
  the pattern only slightly (P0 −318 vs −319 µε). The strain change after injection is small (≤ 16 µε).

## Checks
- Cumulative volume 5.983 ml (both cases). Symmetry THM3a: P0 = P180, P90 = P270 (point symmetry of Load A).
- Effective normal stress on the fracture (consistency of the static aperture):
  - THM3a: σ'_n = −1.2 to −3.0 MPa along the whole fracture at all times → closed; with the LIE relation
    w = w_ini + σ'_n/k_n the fracture would be closed everywhere (σ'_n < −k_n w_ini = −0.1 MPa), i.e. less conductive
    than the static aperture assumed here.
  - THM3b: σ'_n = −0.44 to −0.14 MPa before injection (closed); after injection −0.17 to +0.04 MPa, i.e. w > 0 by the LIE
    relation on 39 % of the length near the inlet (w ≤ 1.4e-6 m) and closed beyond.
  - **Consequence:** the static aperture w_ini overestimates the fracture conductivity where the fracture is under
    compression. An aperture–stress coupling (LIE or VPF) would give higher inlet pressures, in THM3a probably close to the
    intact disc. This is the main modelling uncertainty of these runs, and the spec does not say whether w_ini is the
    aperture under load or before loading (open item for the task team).

## Not included / open
- HM controls HM3a-GW-A-T15, HM3b-GW-A-T15: project files included, not run.
- Loads B and C (mandatory suite), Gneiss (optional).
- Aperture–stress coupling (needs an OGS process with strain-dependent permeability or LIE for THM).
