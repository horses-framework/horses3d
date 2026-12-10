#!/usr/bin/env python3
"""
Plot <case>/errors.csv into <case>/convergence.png.

    python3 plot.py CASE [--history]

Left: error vs sqrt(NDOF) per mesh. Centre: error vs h = 2/N per P, with the order
between the two finest meshes, as in the job summary (README.md explains the expected
orders). Right: error vs P per mesh.

With --history, plot instead the files <case>/CONTROL/N<N>_P<P>.history.csv of
run.py --history K into <case>/history.png: for each P, the error against time per
mesh (top) and the order between consecutive meshes against time (bottom). The runs
are in the asymptotic regime when the orders no longer change with time.
"""
import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

P_COLOURS = {1: "#795548", 2: "#E91E63", 3: "#2196F3", 4: "#4CAF50", 5: "#FF9800", 6: "#9C27B0", 7: "#00BCD4"}
MESH_COLOURS = ["#F44336", "#2196F3", "#9C27B0", "#4CAF50", "#FF9800"]


def main(case):
    case_dir = Path(__file__).resolve().parent / case
    rows = list(csv.DictReader(open(case_dir / "errors.csv")))
    if not rows:
        sys.exit(f"No results in {case_dir / 'errors.csv'}")
    # Only the runs with the build, dt and final time of the last one
    key = lambda r: (r.get("build"), r["dt"], r["t_final"])
    rows = [r for r in rows if key(r) == key(rows[-1])]
    by_p, by_n = defaultdict(dict), defaultdict(dict)
    for r in rows:
        N, P, e = int(r["N"]), int(r["P"]), float(r["L2_total"])
        by_p[P][N] = e
        by_n[N][P] = e

    fig, (ax_dof, ax_h, ax_p) = plt.subplots(1, 3, figsize=(18, 5.5))
    fig.patch.set_facecolor("#FAFAFA")
    fig.suptitle(f"MMS convergence, {case}  (dt = {float(rows[-1]['dt']):g}, t_final = {float(rows[-1]['t_final']):g})",
                 fontweight="bold")
    for ax, xlabel, title in [(ax_dof, r"$\sqrt{\mathrm{NDOF}}$", "Error vs DOF"),
                              (ax_h, r"$h = 2/N$", r"$h$-convergence per $p$"),
                              (ax_p, r"$p$", r"$p$-convergence per mesh")]:
        ax.set_facecolor("#FAFAFA")
        ax.grid(True, which="both", linestyle="--", linewidth=0.5, color="#CCCCCC")
        ax.set_yscale("log")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("$L^2$ error")
        ax.set_title(title, fontweight="bold")
    ax_dof.set_xscale("log")
    ax_h.set_xscale("log")

    for i, N in enumerate(sorted(by_n)):
        ps = sorted(by_n[N])
        e = [by_n[N][p] for p in ps]
        col = MESH_COLOURS[i % len(MESH_COLOURS)]
        ax_dof.plot([(N*(p + 1))**1.5 for p in ps], e, "o-", color=col, mfc="white", mew=2, label=f"{N}x{N}x{N}")
        ax_p.plot(ps, e, "o-", color=col, mfc="white", mew=2, label=f"{N}x{N}x{N}")

    for P in sorted(by_p):
        ns = sorted(by_p[P])
        h = np.array([2.0/n for n in ns])
        e = np.array([by_p[P][n] for n in ns])
        col = P_COLOURS.get(P, "#333333")
        ax_h.plot(h, e, "o", color=col, mfc="white", mew=2)
        if len(ns) > 1:
            # Line through the two finest meshes, labelled with the order between them
            order = np.log(e[-2] / e[-1]) / np.log(h[-2] / h[-1])
            hf = np.geomspace(h.min()/1.2, h.max()*1.2, 20)
            ax_h.plot(hf, e[-1]*(hf/h[-1])**order, "-", color=col, label=f"$p={P}$: {order:.2f} ({ns[-2]}-{ns[-1]})")

    for ax in (ax_dof, ax_h, ax_p):
        ax.legend(fontsize=9)
    ax_p.xaxis.set_major_locator(MultipleLocator(1))
    plt.tight_layout()
    out = case_dir / "convergence.png"
    plt.savefig(out, dpi=150, bbox_inches="tight")
    print(f"Written {out}")


def history(case):
    case_dir = Path(__file__).resolve().parent / case
    runs = defaultdict(dict)        # P -> N -> (t, L2 total)
    for f in (case_dir / "CONTROL").glob("N*_P*.history.csv"):
        m = re.fullmatch(r"N(\d+)_P(\d+)\.history\.csv", f.name)
        rows = list(csv.DictReader(open(f))) if m else []
        if rows:
            runs[int(m[2])][int(m[1])] = (np.array([float(r["t"]) for r in rows]),
                                          np.array([float(r["L2_total"]) for r in rows]))
    if not runs:
        sys.exit(f"No {case_dir / 'CONTROL'}/N*_P*.history.csv: run run.py {case} --history K first")
    meshes = sorted({N for by_n in runs.values() for N in by_n})
    colour = {N: MESH_COLOURS[i % len(MESH_COLOURS)] for i, N in enumerate(meshes)}    # the same in every panel

    ps = sorted(runs)
    fig, axes = plt.subplots(2, len(ps), figsize=(4.5*len(ps) + 1, 8.5), squeeze=False, sharex="col")
    fig.patch.set_facecolor("#FAFAFA")
    fig.suptitle(f"MMS error history, {case}", fontweight="bold")
    for col, P in enumerate(ps):
        ax_e, ax_o = axes[0, col], axes[1, col]
        for ax in (ax_e, ax_o):
            ax.set_facecolor("#FAFAFA")
            ax.grid(True, which="both", linestyle="--", linewidth=0.5, color="#CCCCCC")
        ax_e.set_yscale("log")
        ax_e.set_title(f"$p={P}$", fontweight="bold")
        ax_o.set_xlabel("$t$")
        if col == 0:
            ax_e.set_ylabel("$L^2$ error")
            ax_o.set_ylabel("order between meshes")
        ns = sorted(runs[P])
        for N in ns:
            t, e = runs[P][N]
            ax_e.plot(t[e > 0], e[e > 0], "-", color=colour[N], lw=1.8, label=f"{N}x{N}x{N}")
        # Order between consecutive meshes at the times of the finer one, from the error of
        # the coarser one interpolated in log scale (the same times if dt and K are the same)
        settled = []
        for coarse, fine in zip(ns, ns[1:]):
            (tc, ec), (tf, ef) = runs[P][coarse], runs[P][fine]
            ok = (ef > 0) & (tf >= tc[ec > 0].min()) & (tf <= tc.max())
            if ok.sum() < 2:
                continue
            ec_at = np.exp(np.interp(tf[ok], tc[ec > 0], np.log(ec[ec > 0])))
            order = np.log(ec_at / ef[ok]) / np.log(fine / coarse)
            ax_o.plot(tf[ok], order, "-", color=colour[fine], lw=1.8,
                      label=f"{coarse}-{fine}: {order[-1]:.2f} at $t={tf[ok][-1]:g}$")
            settled.extend(order[tf[ok] >= 0.5 * tf[ok][-1]])
        if settled:    # the scale of the second half of the runs, not of the first steps
            ax_o.set_ylim(min(settled) - 1, max(settled) + 1)
        for ax in (ax_e, ax_o):
            if ax.lines:
                ax.legend(fontsize=9)
    plt.tight_layout()
    out = case_dir / "history.png"
    plt.savefig(out, dpi=150, bbox_inches="tight")
    print(f"Written {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("--history", action="store_true",
                    help="plot <case>/CONTROL/N<N>_P<P>.history.csv (run.py --history K) into <case>/history.png")
    args = ap.parse_args()
    (history if args.history else main)(args.case)
