"""Temperature snapshots of the parametric heat equation: one row per numerical
method, one column per time, next to the conductivity map of the material.

Make the data from the repository root (times in units of L^2/alpha_0):
  PP_SNAPSHOTS=0.005,0.02,0.05,0.2 PP_DTS=1e-3 PP_NOP=8 PP_CASES=blocks \
    julia --project=. -e 'using Jexpresso; Jexpresso.run_case("Parabolic", "heatParametric2d")'
then:
  python tools/plot_parametric_parabolic_snapshots.py output/Parabolic/heatParametric2d/output blocks snapshots.png
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

folder, case, target = sys.argv[1:4]
METHODS = [("full", "Full SEM"), ("condensed", "Condensed SEM"), ("fft", "FFT"), ("chebyshev", "Chebyshev")]


def read(method):
    with open(os.path.join(folder, f"snapshots_{case}_s1_{method}.csv")) as io:
        rows = list(csv.reader(io))
    a = np.array(rows[1:], dtype=float)
    n = int(round(np.sqrt(len(a))))
    return [float(h[2:]) for h in rows[0][3:]], [a[:, c].reshape(n, n) for c in range(2, a.shape[1])]


data = [(label, *read(m)) for m, label in METHODS]
times = data[0][1]
umax = max(u.max() for _, _, f in data for u in f[1:])
box = dict(origin="lower", extent=(0, 1, 0, 1), interpolation="bilinear")

fig = plt.figure(figsize=(12.6, 10.2), layout="constrained")
left, right = fig.subfigures(1, 2, width_ratios=[1, 3.6])
ax = left.subplots(4, 1)
for a in ax[1:]:
    a.axis("off")
al = ax[0].imshow(data[0][2][0], norm=LogNorm(0.1, 10), cmap="Greys", origin="lower", extent=(0, 1, 0, 1))
ax[0].set_title("Conductivity α", fontsize=11)
ax[0].set_xticks([]); ax[0].set_yticks([])
left.colorbar(al, ax=ax[1], location="top", shrink=0.9, fraction=0.5, label="α (log scale)")

axes = right.subplots(4, len(times), squeeze=False)
for r, (label, _, fields) in enumerate(data):
    axes[r, 0].set_ylabel(label, fontsize=11)
    for c, u in enumerate(fields[1:]):
        a = axes[r, c]
        im = a.imshow(u, vmin=0, vmax=umax, cmap="inferno", **box)
        a.contour(u, levels=np.linspace(0, umax, 11)[1:-1], extent=(0, 1, 0, 1), colors="white", linewidths=0.5, alpha=0.6)
        if case == "blocks":
            for k in (0.25, 0.5, 0.75):
                a.axhline(k, color="white", lw=0.4, ls=":"); a.axvline(k, color="white", lw=0.4, ls=":")
        a.set_xticks([]); a.set_yticks([])
        a.set_xlabel(f"max u = {u.max():.4f}", fontsize=9)
        if r == 0:
            a.set_title(f"t = {times[c]:g}", fontsize=11)
right.colorbar(im, ax=axes, location="bottom", shrink=0.6, aspect=40, label="u, scaled temperature above the walls")
fig.savefig(target, dpi=170)
