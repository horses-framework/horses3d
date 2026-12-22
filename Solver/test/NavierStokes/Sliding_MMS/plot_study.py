"""
Figures and table of the Sliding_MMS verification study (README.md).

Reads RESULTS/Sliding_MMS_{conv,static}_gauss_p*.history (written by the
ProblemFile: t, L2 errors of rho, rhou, rhov, rhow, rhoE, relative mass drift,
rotor angle) and writes error_vs_p.png and error_vs_time.png.

Usage (from this directory, after the runs):
    python3 plot_study.py
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
KINDS = (("conv", "sliding", "o-"), ("static", "static", "s--"))

runs = {}
for kind, _, _ in KINDS:
    for n in (1, 2, 3, 4):
        f = os.path.join(here, "RESULTS", "Sliding_MMS_%s_gauss_p%d.history" % (kind, n))
        if os.path.isfile(f):
            runs[kind, n] = np.loadtxt(f, comments="#", ndmin=2)

print("| mesh | P | rho | rhou | rhov | rhow | rhoE | mass drift |")
print("|---|---|---|---|---|---|---|---|")
for kind, label, _ in KINDS:
    for n in (1, 2, 3, 4):
        if (kind, n) in runs:
            r = runs[kind, n][-1]
            print("| %s | %d | %.3e | %.3e | %.3e | %.3e | %.3e | %.1e |" % ((label, n) + tuple(r[1:7])))

fig, ax = plt.subplots(figsize=(5, 4))
for col, name, color in ((1, "$\\rho$", "C0"), (5, "$\\rho E$", "C1")):
    for kind, label, style in KINDS:
        P = [n for n in (1, 2, 3, 4) if (kind, n) in runs]
        ax.semilogy(P, [runs[kind, n][-1, col] for n in P], style, color=color, label="%s, %s" % (name, label))
ax.set_xlabel("P")
ax.set_ylabel("L2 error at t = 1")
ax.set_xticks([1, 2, 3, 4])
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(here, "error_vs_p.png"), dpi=150)

fig, ax = plt.subplots(figsize=(6, 4))
for (kind, n), d in sorted(runs.items(), key=lambda r: r[0][1]):
    ax.semilogy(d[1:, 0], d[1:, 1], "-" if kind == "conv" else "--", color="C%d" % (n - 1),
                label="P = %d, %s" % (n, "sliding" if kind == "conv" else "static"))
ax.set_xlabel("t")
ax.set_ylabel("density L2 error")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=7, ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(here, "error_vs_time.png"), dpi=150)
