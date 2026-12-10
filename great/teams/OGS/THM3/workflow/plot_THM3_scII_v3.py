"""Plots of the UFZ Scenario II results for THM3a and THM3b (static fracture), spec v3, read from the CSV
files of export_THM3_scII_v3.py. The intact disc THM2 (spec v3) is shown as reference (dotted, P0).

Figures (written to <results_dir>):
  UFZ_THM3_scII_histories.png  T, p, eps_vol at P0...P270 and inlet p_in, T_in per case
  UFZ_THM3_scII_profiles.png   T, p, eps_vol on r_p = 0.065 m at the snapshot times (theta convention)
  UFZ_THM3_scII_fracture.png   p and effective normal stress along the fracture at the snapshot times

Usage: python plot_THM3_scII_v3.py <results_dir> [--ref <THM2 v3 results dir>]
"""
import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("res")
ap.add_argument("--cases", nargs="+", default=["THM3a-GW-A-T300", "THM3b-GW-A-T300"])
ap.add_argument("--ref", default=None, help="folder with UFZ_THM2-GW-A-T300_*.csv (spec v3)")
a = ap.parse_args()
PCOL = {"P0": "#257de0", "P90": "#f47230", "P180": "#00b894", "P270": "#6a4ce2"}
SNAP = [2000, 2060, 3800, 5600]
SCOL = ["#9ab8e0", "#5b8fd6", "#2a63b8", "#0f3a7a"]   # sequential, one hue: time
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.color": "#d9d9d9", "grid.linewidth": 0.5,
                     "legend.frameon": False, "legend.fontsize": 7, "lines.linewidth": 1.5})
R = None
if a.ref and os.path.exists(f"{a.ref}/UFZ_THM2-GW-A-T300_points.csv"):
    R = pd.read_csv(f"{a.ref}/UFZ_THM2-GW-A-T300_points.csv")
    RI = pd.read_csv(f"{a.ref}/UFZ_THM2-GW-A-T300_inlet.csv")


def shade(ax):
    ax.axvspan(2000, 2020, color="0.92", zorder=0)
    ax.set_xlim(0, 5600); ax.set_xlabel("t [s]")


fig, ax = plt.subplots(len(a.cases), 4, figsize=(18, 4.3 * len(a.cases)), squeeze=False)
for row, c in enumerate(a.cases):
    P = pd.read_csv(f"{a.res}/UFZ_{c}_points.csv"); I = pd.read_csv(f"{a.res}/UFZ_{c}_inlet.csv")
    for n, col in PCOL.items():
        ax[row, 0].plot(P.t, P[f"T_{n}"], color=col, label=n)
        ax[row, 1].plot(P.t, P[f"p_{n}"], color=col, label=n)
        ax[row, 2].plot(P.t, P[f"eps_vol_{n}"] * 1e6, color=col, label=n)
    ax[row, 3].plot(I.t, I.p_in, color="#191919", label=r"$p_\mathrm{in}$")
    if R is not None:
        kw = dict(color="#666666", ls=":", lw=1.2, label="P0, THM2 (intact)")
        ax[row, 0].plot(R.t, R.T_P0, **kw); ax[row, 1].plot(R.t, R.p_P0, **kw)
        ax[row, 2].plot(R.t, R.eps_vol_P0 * 1e6, **kw)
        ax[row, 3].plot(RI.t, RI.p_in, color="#666666", ls=":", lw=1.2, label=r"$p_\mathrm{in}$, THM2 (intact)")
    a3 = ax[row, 3].twinx(); a3.plot(I.t, I.T_in, color="#f47230", label=r"$T_\mathrm{in}$"); a3.grid(False)
    a3.set_ylabel(r"$T_\mathrm{in}$ [°C]")
    ax[row, 0].set_ylabel(f"{c}\nT [°C]"); ax[row, 1].set_ylabel("p (gauge) [MPa]")
    ax[row, 2].set_ylabel(r"$\varepsilon_\mathrm{vol}$ [$\mu\varepsilon$]"); ax[row, 3].set_ylabel(r"$p_\mathrm{in}$ [MPa]")
    titles = ["temperature on r = 0.065 m", "pore pressure on r = 0.065 m", "volumetric strain on r = 0.065 m",
              "inlet (centre node)"]
    for k, x in enumerate(ax[row]):
        shade(x); x.set_title(f"{c}: {titles[k]}", fontsize=9)
    h1, l1 = ax[row, 3].get_legend_handles_labels(); h2, l2 = a3.get_legend_handles_labels()
    ax[row, 3].legend(h1 + h2, l1 + l2, loc="center right")
    for x in ax[row, :3]:
        x.legend(loc="best")
fig.suptitle("UFZ / OGS 6.5.9 - GREAT cell Scenario II, static fracture, Load A, spec v3", fontsize=11)
fig.tight_layout(); fig.savefig(f"{a.res}/UFZ_THM3_scII_histories.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(len(a.cases), 3, figsize=(15, 4.3 * len(a.cases)), squeeze=False)
for row, c in enumerate(a.cases):
    D = pd.read_csv(f"{a.res}/UFZ_{c}_profiles.csv")
    for i, ts in enumerate(SNAP):
        d = D[np.isclose(D.t, ts)]
        kw = dict(color=SCOL[i], label=f"t = {ts} s")
        ax[row, 0].plot(d.theta_deg, d["T"], **kw); ax[row, 1].plot(d.theta_deg, d["p"], **kw)
        ax[row, 2].plot(d.theta_deg, d.eps_vol * 1e6, **kw)
    for k, (x, lab) in enumerate(zip(ax[row], ["T [°C]", "p (gauge) [MPa]", r"$\varepsilon_\mathrm{vol}$ [$\mu\varepsilon$]"])):
        x.set_xlim(0, 360); x.set_xticks(range(0, 361, 45)); x.set_xlabel(r"$\theta$ [deg]")
        x.set_ylabel(lab); x.legend(loc="best"); x.set_title(f"{c} on r = 0.065 m", fontsize=9)
fig.tight_layout(); fig.savefig(f"{a.res}/UFZ_THM3_scII_profiles.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(len(a.cases), 3, figsize=(15, 4.0 * len(a.cases)), squeeze=False)
for row, c in enumerate(a.cases):
    F = pd.read_csv(f"{a.res}/UFZ_{c}_fracture.csv")
    for i, ts in enumerate(SNAP):
        d = F[np.isclose(F.t, ts)].sort_values("x")
        kw = dict(color=SCOL[i], label=f"t = {ts} s")
        ax[row, 0].plot(d.x * 1e3, d.p, **kw); ax[row, 1].plot(d.x * 1e3, d["T"], **kw)
        ax[row, 2].plot(d.x * 1e3, d.sigma_eff_n, **kw)
    for x, lab in zip(ax[row], ["p (gauge) [MPa]", "T [°C]", r"$\sigma'_n$ [MPa] (tension +)"]):
        x.set_xlabel("x along the fracture [mm]"); x.set_ylabel(lab); x.legend(loc="best")
        x.set_title(f"{c}: fracture line y = 0", fontsize=9)
    ax[row, 2].axhline(0, color="#191919", lw=0.8)
fig.tight_layout(); fig.savefig(f"{a.res}/UFZ_THM3_scII_fracture.png", dpi=150); plt.close(fig)
print("saved UFZ_THM3_scII_{histories,profiles,fracture}.png in", a.res)
