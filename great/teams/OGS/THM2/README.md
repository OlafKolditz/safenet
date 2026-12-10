# UFZ – GREAT cell Scenario II, THM2 (Load A), specification v3

Team: UFZ (Helmholtz Centre for Environmental Research), contact O. Kolditz
Specification: GREAT Cell Modelling Specification v3 (09.12.2026), Scenario II, outputs per Section 8.2
Cases: `THM2-GW-A-T300` (Greywacke) and `THM2-GN-A-T300` (Gneiss). Run 10.12.2026, OGS 6.5.9.

Changes from the spec v2 set (`comparison/UFZ`): injection ramp 2000–2020 s; Q_m = 999.1 kg/m³ × Q2D;
IAPWS-IF97 water at 9 MPa incl. compressibility; energy-consistent inlet heat source
Q_T = Q_m c_w (T_in − T_w) instead of a fixed 15 °C. Details and results: `results/model_description.md`.

## Folders
| Folder | Content |
|---|---|
| `simulation/` | OGS project files, meshes (`domain.vtu` + 21 boundary/point meshes, `great_cell.msh`), generators `make_THM2_scII_prj_v3.py`, `make_great_cell_mesh.py`, IF97 fit `fit_if97.py`, inlet heat source `st_inlet_v3.py`, OGS logs |
| `results/` | Output files of Section 8.2 for both cases, `model_description.md`, overview plots |
| `workflow/` | `export_THM2_scII_v3.py` (OGS output → spec files), `plot_THM2_scII_v3.py` (plots), `plot_epsvol_angles_v3.py` (ε_vol in both angle conventions) |

## Workflow
```
cd simulation
python make_THM2_scII_prj_v3.py --load A        # THM2-GW-A-T300.prj, THM2-GN-A-T300.prj (--T0 300 15 adds HM controls)
ogs -o out THM2-GW-A-T300.prj                   # OGS 6.5.9, about 57 min each on one core
ogs -o out THM2-GN-A-T300.prj                   # st_inlet_v3.py must be in the same folder
cd ../workflow
python export_THM2_scII_v3.py ../simulation/out ../results
python plot_THM2_scII_v3.py ../results --ref ../../../comparison/UFZ/results
python plot_epsvol_angles_v3.py ../results      # eps_vol on r_p in theta and lab phi convention
```
Python packages: numpy, pandas, matplotlib, pyvista, iapws (fit only), gmsh (mesh only).

## Not included
- Isothermal HM controls (`HM2-GW-A-T15`, `HM2-GN-A-T15`).
- Raw OGS output (`simulation/out/`), reproducible from the project files.
