"""Rocket figure for the README. Run prometheus.jl and prometheus_montecarlo.jl first.
python3 scripts/plot_prometheus.py   (needs numpy and matplotlib)"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.family": "Helvetica Neue", "font.size": 10, "text.color": INK,
                     "axes.edgecolor": GRID, "axes.labelcolor": MUTED, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})

sim = np.genfromtxt(ROOT / "out/prometheus.csv", delimiter=",", names=True)

# TeleMetrum GPS: the second column named altitude, one point per new fix
rows = list(csv.reader(open(next((ROOT / "data/prometheus").glob("*TeleMetrum.csv")))))
head = [h.strip() for h in rows[0]]
i_t, i_g = head.index("time"), len(head) - 1 - head[::-1].index("altitude")
t, g = np.array([(float(r[i_t]), float(r[i_g])) for r in rows[1:]]).T
pad = g[t < 0].mean()
new = np.r_[False, np.diff(g) != 0] & (t > 0) & (t < 31)
gps = (t[new], g[new] - pad)

fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), gridspec_kw={"width_ratios": [1.25, 1]})
a.plot(sim["t_s"], sim["height_m"], color=BLUE, lw=2, label="Simulation, true height")
a.plot(sim["t_s"], sim["metrum_baro_height_m"], color=AQUA, lw=2, label="Measured, barometer")
a.scatter(*gps, s=26, color=ORANGE, edgecolor="white", linewidth=1, zorder=3, label="Measured, GPS")
a.set(xlabel="Seconds after launch", ylabel="Height above the pad, m", xlim=(0, 31), ylim=(0, 4600))
a.set_title("Prometheus 2022, nothing tuned", loc="left", fontsize=11, fontweight="bold")
a.grid(axis="y", color=GRID, lw=0.8); a.set_axisbelow(True)
a.legend(frameon=False, loc="lower right")

mc = np.loadtxt(ROOT / "out/prometheus_mc.csv", skiprows=1)
b.hist(mc, bins=50, color=BLUE, edgecolor="white", linewidth=0.8)
b.axvline(gps[1].max(), color=ORANGE, lw=2)
b.set_ylim(0, b.get_ylim()[1] * 1.12)
b.text(gps[1].max() + 25, b.get_ylim()[1] * 0.95, f"GPS {gps[1].max():.0f} m", color=INK, va="center")
b.set(xlabel="Peak height, m", ylabel="Flights")
b.set_title(f"Predicted spread, {len(mc):,} flights", loc="left", fontsize=11, fontweight="bold")
b.grid(axis="y", color=GRID, lw=0.8); b.set_axisbelow(True)

fig.tight_layout(w_pad=3)
(ROOT / "docs").mkdir(exist_ok=True)
fig.savefig(ROOT / "docs/prometheus.png", dpi=160)
