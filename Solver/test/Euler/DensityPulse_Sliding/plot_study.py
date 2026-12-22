"""
Figures and tables of the DensityPulse_Sliding verification study (README.md).

Reads RESULTS/DensityPulse_Sliding_*.history (written by the ProblemFile every 0.1 time
units: t, L2 errors of rho, rhou, rhov, rhow, rhoE, relative mass drift, rotor
angle) and writes, in this directory:
    error_vs_p_gauss.png      final density error vs P, sliding and static
    error_vs_time_gauss.png   density error vs time, sliding and static
    mass_vs_time_gauss.png    relative mass drift vs time
    error_vs_speed_p3.png     final density error vs rotation speed, P = 3
    error_vs_p_gl.png         Gauss vs Gauss-Lobatto (appendix)
and prints the final values as Markdown table rows. Missing runs are skipped.

Usage (from this directory, after the runs):
    python3 plot_study.py
"""
import glob
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
results = os.path.join(here, "RESULTS")

# Pulse centre crossing the sliding interface r = 1.8 (section 2 of the README)
T_OUT, T_IN = 1.8 / np.sqrt(2.0), 6.0 - 1.8 / np.sqrt(2.0)


def name(kind, nodes, n, suffix=""):
    """kind "" (sliding) or "static_", nodes "gauss" or "gl" (GaussLobattoRuns)"""
    run = "static" if kind else "conv"
    return "DensityPulse_Sliding_%s_%sp%d%s" % (run, "gauss_" if nodes == "gauss" else "", n, suffix)


def load(case):
    f = os.path.join(results, case + ".history")
    if not os.path.isfile(f):
        return None
    d = np.loadtxt(f, comments="#", ndmin=2)
    return d if d.shape[0] > 1 else None


def final(case):
    d = load(case)
    return None if d is None else d[-1]


def table(title, rows):
    print("\n" + title)
    print("| case | t | e_rho | e_rhou | e_rhov | e_rhow | e_rhoE | mass drift | rotor angle |")
    print("|---|---|---|---|---|---|---|---|---|")
    for case in rows:
        r = final(case)
        if r is not None:
            print("| `%s` | %.4f | %.4e | %.4e | %.4e | %.2e | %.4e | %.2e | %.4f |" % ((case,) + tuple(r)))


def marks(ax):
    for t in (T_OUT, T_IN):
        ax.axvline(t, color="0.6", lw=0.8, ls="--")


def error_vs_p(nodes, fname):
    fig, ax = plt.subplots(figsize=(5, 4))
    for kind, label, m in (("", "sliding, $\\omega = 1$", "o-"), ("static_", "static (no sliding block)", "s--")):
        P, e = [], []
        for n in (1, 2, 3, 4):
            r = final(name(kind, nodes, n))
            if r is not None:
                P.append(n)
                e.append(r[1])
        if P:
            ax.semilogy(P, e, m, label=label)
    ax.set_xlabel("P")
    ax.set_ylabel("density L2 error at t = 6")
    ax.set_xticks([1, 2, 3, 4])
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(here, fname), dpi=150)
    plt.close(fig)


def vs_time(col, ylabel, fname, logy=True):
    fig, ax = plt.subplots(figsize=(6, 4))
    for n in (1, 2, 3, 4):
        for kind, ls in (("", "-"), ("static_", "--")):
            d = load(name(kind, "gauss", n))
            if d is None:
                continue
            y = np.abs(d[:, col]) if logy else d[:, col]
            lab = "P = %d, %s" % (n, "sliding" if kind == "" else "static")
            (ax.semilogy if logy else ax.plot)(d[:, 0], y, ls, label=lab, color="C%d" % (n - 1))
    marks(ax)
    ax.set_xlabel("t")
    ax.set_ylabel(ylabel)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(here, fname), dpi=150)
    plt.close(fig)


def error_vs_speed():
    cases = [(0.0, name("", "gauss", 3, "_w0")), (0.25, name("", "gauss", 3, "_w025")),
             (0.5, name("", "gauss", 3, "_w05")), (1.0, name("", "gauss", 3)),
             (2.0, name("", "gauss", 3, "_w2"))]
    w, e = [], []
    for omega, case in cases:
        r = final(case)
        if r is not None:
            w.append(omega)
            e.append(r[1])
    if not w:
        return
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.semilogy(w, e, "o-", label="sliding, P = 3")
    r = final(name("static_", "gauss", 3))
    if r is not None:
        ax.axhline(r[1], color="k", ls="--", label="static, P = 3")
    ax.set_xlabel("rotation speed $\\omega$")
    ax.set_ylabel("density L2 error at t = 6")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(here, "error_vs_speed_p3.png"), dpi=150)
    plt.close(fig)


def gauss_vs_gl():
    fig, ax = plt.subplots(figsize=(5, 4))
    for nodes, c in (("gauss", "C0"), ("gl", "C1")):
        for kind, m in (("", "o-"), ("static_", "s--")):
            P, e = [], []
            for n in (1, 2, 3, 4):
                r = final(name(kind, nodes, n))
                if r is not None:
                    P.append(n)
                    e.append(r[1])
            if P:
                lab = "%s, %s" % ("Gauss" if nodes == "gauss" else "Gauss-Lobatto",
                                  "sliding" if kind == "" else "static")
                ax.semilogy(P, e, m, color=c, label=lab)
    ax.set_xlabel("P")
    ax.set_ylabel("density L2 error at t = 6")
    ax.set_xticks([1, 2, 3, 4])
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(here, "error_vs_p_gl.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    error_vs_p("gauss", "error_vs_p_gauss.png")
    vs_time(1, "density L2 error", "error_vs_time_gauss.png")
    vs_time(6, "relative mass drift", "mass_vs_time_gauss.png")
    error_vs_speed()
    gauss_vs_gl()
    table("p-convergence (Gauss)", [name(k, "gauss", n) for n in (1, 2, 3, 4) for k in ("", "static_")])
    table("Rotation speed (P = 3)", [name("", "gauss", 3, w) for w in ("_w0", "_w025", "_w05", "", "_w2")])
    table("Time error (P = 4)", [name("", "gauss", 4), name("", "gauss", 4, "_halfdt")])
    table("Gauss-Lobatto (appendix)", [name(k, "gl", n) for n in (1, 2, 3, 4) for k in ("", "static_")])
    print("\nRuns found: %d" % len(glob.glob(os.path.join(results, "DensityPulse_Sliding_*.history"))))
