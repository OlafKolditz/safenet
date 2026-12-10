# UFZ – GREAT cell Scenario II, THM3a and THM3b (Greywacke, Load A), specification v3

Team: UFZ/TUBAF (OpenGeoSys 6.5.9), run 10.12.2026. Static fracture as an equivalent continuum (1 mm zone),
otherwise identical to `SCII/THM2`. Details, results and checks: `results/model_description.md`.

## Folders
| Folder | Content |
|---|---|
| `simulation/THM3a`, `simulation/THM3b` | OGS project files (THM run and HM control), meshes, `great_cell_<case>.msh`, OGS logs |
| `simulation/` | generators `make_great_cell_mesh_frac.py`, `make_THM3_scII_prj_v3.py`; inlet heat source `st_inlet_v3.py` |
| `results/` | spec Section 8.2 files per case (`points`, `inlet`, `profiles`, `field_t<time>.vtu`), `fracture.csv`, plots |
| `workflow/` | `export_THM3_scII_v3.py`, `plot_THM3_scII_v3.py` |

## Workflow
```
cd simulation/THM3a
python ../make_great_cell_mesh_frac.py --case THM3a      # meshes (gmsh); included
python ../make_THM3_scII_prj_v3.py --bench 3a --T0 300 15  # THM3a-GW-A-T300.prj, HM3a-GW-A-T15.prj
cp ../st_inlet_v3.py . && ogs -o out THM3a-GW-A-T300.prj  # about 80 min on one core
cd ../../workflow
python export_THM3_scII_v3.py ../simulation/THM3a/out ../results --cases THM3a-GW-A-T300
python plot_THM3_scII_v3.py ../results --ref ../../THM2/results
```
(same for THM3b with `--case THM3b`, `--bench 3b`; `--load B|C` for the other mandatory loads)

## Not included
HM controls (not run), Loads B and C, Gneiss; raw OGS output (reproducible).
