"""Volumetric strain on the probe circle r = 0.065 m, plotted in both angle conventions
(GREAT Cell Modelling Specification v3, Sect. 3.1):
  theta : ccw from +x, PEE 1 at 0 deg (specification convention, used in all output files)
  phi   : clockwise from the top of the lab schematic (Pan2026 Fig. 3), PEE 2 at 0 deg,
          phi = (-theta - 22.5) mod 360
Reads UFZ_<case>_profiles.csv (export_THM2_scII_v3.py).

Usage: python plot_epsvol_angles_v3.py <results_dir>
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

res = sys.argv[1] if len(sys.argv) > 1 else "../results"
CASES = ["THM2-GW-A-T300", "THM2-GN-A-T300"]
NAME = {"GW": "Greywacke", "GN": "Gneiss"}
SNAP = [2000, 2060, 3800, 5600]
cmap = plt.get_cmap("viridis")
# PEE i centred at theta = -(i-1)*22.5 (clockwise numbering), i = 1..8 and 1a..8a opposite
pee_th = {f"{i}": (-(i - 1) * 22.5) % 360 for i in range(1, 9)}
pee_th.update({f"{i}a": (pee_th[f"{i}"] + 180) % 360 for i in range(1, 9)})


def phi_of(theta):
    return (-np.asarray(theta) - 22.5) % 360


fig, ax = plt.subplots(2, 2, figsize=(15, 9), sharey="row")
for row, c in enumerate(CASES):
    D = pd.read_csv(f"{res}/UFZ_{c}_profiles.csv")
    for i, ts in enumerate(SNAP):
        d = D[np.isclose(D.t, ts)].sort_values("theta_deg")
        th, e = d.theta_deg.values, d.eps_vol.values * 1e6
        kw = dict(color=cmap(i / (len(SNAP) - 1)), label=f"t = {ts} s")
        # close the circle for plotting
        ax[row, 0].plot(np.r_[th, 360], np.r_[e, e[0]], **kw)
        ph = phi_of(th); o = np.argsort(ph)
        ax[row, 1].plot(np.r_[ph[o], 360], np.r_[e[o], e[o][0]], **kw)
    for col, conv in enumerate(("theta", "phi")):
        a = ax[row, col]
        lo = a.get_ylim()[0] if col else None
        for n, t in pee_th.items():
            x = t if conv == "theta" else float(phi_of(t))
            a.axvline(x, color="0.85", lw=0.6, zorder=0)
            a.text(x, 1.0, n, transform=a.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.5, color="0.4")
        if conv == "theta":
            for p, x in (("P0", 0), ("P90", 90), ("P180", 180), ("P270", 270)):
                a.annotate(p, (x, 0), xycoords=("data", "axes fraction"), xytext=(0, 3),
                           textcoords="offset points", ha="center", fontsize=7, color="tab:red")
        a.set_xlim(0, 360); a.set_xticks(range(0, 361, 45)); a.grid(alpha=0.3)
    ax[row, 0].set_ylabel(f"{NAME[c.split('-')[1]]}\n" + r"$\varepsilon_\mathrm{vol}$ [$\mu\varepsilon$]")
    ax[row, 0].set_title(f"{c}: " + r"spec convention $\theta$ (ccw from +x, PEE 1 at 0°)", pad=14, fontsize=10)
    ax[row, 1].set_title(f"{c}: " + r"lab convention $\varphi$ (cw from top, PEE 2 at 0°)", pad=14, fontsize=10)
ax[1, 0].set_xlabel(r"$\theta$ [deg]"); ax[1, 1].set_xlabel(r"$\varphi = (-\theta - 22.5°)$ mod 360° [deg]")
fig.suptitle("UFZ / OGS 6.5.9 - GREAT cell Scenario II, THM2, Load A, spec v3: volumetric strain on r = 0.065 m",
             fontsize=12)
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=len(SNAP), fontsize=9, frameon=False)
fig.tight_layout(rect=(0, 0.035, 1, 1))
fig.savefig(f"{res}/UFZ_THM2_scII_epsvol_angles.png", dpi=150)
# table in the lab convention: eps_vol at integer phi = 0...359 deg, i.e. theta = (-phi - 22.5) mod 360
# (periodic linear interpolation of the 1-deg theta profile)
for c in CASES:
    D = pd.read_csv(f"{res}/UFZ_{c}_profiles.csv")
    rows = []
    for ts in SNAP:
        d = D[np.isclose(D.t, ts)].sort_values("theta_deg")
        ph = np.arange(0.0, 360.0, 1.0)
        th = (-ph - 22.5) % 360
        e = np.interp(th, np.r_[d.theta_deg, 360.0], np.r_[d.eps_vol, d.eps_vol.iloc[0]])
        rows.append(pd.DataFrame({"t": ts, "phi_deg": ph, "theta_deg": th, "eps_vol": e}))
    pd.concat(rows).to_csv(f"{res}/UFZ_{c}_epsvol_phi.csv", index=False, float_format="%.10g")
print(f"saved {res}/UFZ_THM2_scII_epsvol_angles.png and UFZ_<case>_epsvol_phi.csv")
