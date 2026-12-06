#!/usr/bin/env python3
"""Diagnostics of the string nodes: positions, force constants and replica exchange.

results/node_positions.dat   one row per output step, one column per node: position
                             of each node along the path, scaled to [0, 1]
results/force_constants.dat  same layout: force constant of the umbrella bias on
                             each node (kcal/mol/(amu Å^2)), adapted on the fly
results/plot.REX             step + one column per replica: the node each replica
                             sits on (plot_final.REX: same for the PMF stage)
results/histogram.REX        accepted exchanges between neighbouring nodes

Healthy runs show parallel, non-crossing node positions, force constants that
stabilise, and replicas that random-walk along the string.

Usage:  python scripts/plot_nodes_and_rex.py [--stage string|final]
"""
import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

import asm_plot_style as st


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=st.RESULTS)
    ap.add_argument("--dt", type=float, default=0.001, help="time step in ps")
    ap.add_argument("--output-period", type=int, default=100,
                    help="steps between rows of node_positions.dat / force_constants.dat")
    ap.add_argument("--stage", choices=["string", "final"], default="final",
                    help="which REX file to show: plot.REX (string) or plot_final.REX (PMF stage)")
    ap.add_argument("--highlight", default="1,30,60,90", help="replicas to highlight in the REX panel")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    st.apply_style()
    res = Path(a.results)

    pos = np.loadtxt(res / "node_positions.dat")
    fc = np.loadtxt(res / "force_constants.dat")
    t = np.arange(pos.shape[0]) * a.output_period * a.dt  # rows: steps 0, 100, 200, ...
    rex = np.loadtxt(res / ("plot.REX" if a.stage == "string" else "plot_final.REX"))
    trex = rex[:, 0] * a.dt
    hist_file = res / ("histogram.REX" if a.stage == "string" else "histogram_final.REX")
    hist = np.loadtxt(hist_file)

    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5))
    ax = axs[0, 0]
    ax.plot(t, pos, color=st.ACCENT, lw=0.6)
    ax.set_title("Node positions along the string")
    ax.set_xlabel("time (ps)"); ax.set_ylabel("node position (scaled to [0, 1])")

    ax = axs[0, 1]
    ax.plot(t, fc, color=st.ACCENT, lw=0.5, alpha=0.6)
    ax.set_title("Adaptive force constants (all nodes)")
    ax.set_xlabel("time (ps)"); ax.set_ylabel("force constant (kcal·mol$^{-1}$ amu$^{-1}$ Å$^{-2}$)")
    ax.text(0.98, 0.95, f"final median: {np.median(fc[-1]):.0f}", transform=ax.transAxes,
            ha="right", va="top", color=st.TEXT2, fontsize=9)

    ax = axs[1, 0]
    hl = [int(i) for i in a.highlight.split(",") if i]
    for r in range(1, rex.shape[1]):
        if r not in hl:
            ax.plot(trex, rex[:, r], color=st.GRID, lw=0.6, zorder=1)
    for c, r in zip(st.CV_COLORS, hl):
        ax.plot(trex, rex[:, r], color=c, lw=1.2, label=f"replica {r}", zorder=3)
    ax.set_title(f"Replica exchange ({'string' if a.stage == 'string' else 'PMF'} stage)")
    ax.set_xlabel("time (ps)"); ax.set_ylabel("string node occupied")
    ax.legend(loc="upper left", ncol=len(hl), fontsize=8.5, bbox_to_anchor=(0, 1.0))
    ax.set_ylim(0, rex.shape[1] + 22)

    ax = axs[1, 1]
    pairs = np.arange(1, len(hist) + 1)
    ax.bar(pairs, hist, width=0.8, color=st.ACCENT)
    ax.set_title("Accepted exchanges between neighbouring nodes")
    ax.set_xlabel("node pair (i, i+1)"); ax.set_ylabel("accepted exchanges")
    ax.grid(axis="x", visible=False)
    fig.tight_layout()
    st.savefig(fig, "nodes_and_rex.png", a.out)


if __name__ == "__main__":
    main()
