#!/usr/bin/env python3
"""Plot the string convergence (results/convergence.dat).

convergence.dat has two columns: simulation step and the RMSD (amu^1/2 Å)
between the current string and its history. The string is usually considered
converged when the RMSD stays below ~0.1 for 1.5-2 ps.

Usage:  python scripts/plot_convergence.py [--dt 0.001] [--threshold 0.1]
"""
import argparse

import numpy as np
import matplotlib.pyplot as plt

import asm_plot_style as st


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--file", default=st.RESULTS / "convergence.dat")
    ap.add_argument("--dt", type=float, default=0.001, help="MD time step in ps (default 1 fs)")
    ap.add_argument("--threshold", type=float, default=0.1)
    ap.add_argument("--out", default=None, help="output folder (default: figures/)")
    a = ap.parse_args()

    st.apply_style()
    step, rmsd = np.loadtxt(a.file, unpack=True)
    t = step * a.dt  # ps

    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    ax.plot(t, rmsd, color=st.ACCENT, lw=1.8)
    ax.axhline(a.threshold, color=st.TEXT2, lw=1, ls="--")
    ax.text(0.12 * t[-1], a.threshold - 0.015, f"convergence criterion: RMSD < {a.threshold}", color=st.TEXT2,
            ha="left", va="top", fontsize=9)
    ax.set_xlabel("time (ps)")
    ax.set_ylabel("string RMSD (amu$^{1/2}$ Å)")
    ax.set_title("String convergence")
    ax.set_xlim(0, t[-1] * 1.01)
    ax.set_ylim(0, None)
    # the last point is always 0: the RMSD is measured against the final string
    print(f"string phase: {t[-1]:.1f} ps; RMSD over the last 2 ps: "
          f"{rmsd[t > t[-1] - 2][:-1].mean():.3f} amu^1/2 Å")
    st.savefig(fig, "convergence.png", a.out)


if __name__ == "__main__":
    main()
