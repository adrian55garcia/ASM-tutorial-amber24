#!/usr/bin/env python3
"""Plot how the string (the path in CV space) evolves during the optimisation.

Every 100 steps ASM writes results/<step>.string: one row per node, one column
per CV. 0.string is the initial guess interpolated onto the nodes and
0_final_CV.string is the converged (averaged) string, whose first column is the
path coordinate s of each node.

Usage:  python scripts/plot_string_evolution.py [--every 2500]
"""
import argparse
import re

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable

import asm_plot_style as st


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=st.RESULTS)
    ap.add_argument("--every", type=int, default=2500, help="plot one snapshot every N steps")
    ap.add_argument("--dt", type=float, default=0.001, help="time step in ps")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    st.apply_style()

    from pathlib import Path
    res = Path(a.results)
    steps = sorted(int(m.group(1)) for f in res.glob("*.string")
                   if (m := re.fullmatch(r"(\d+)\.string", f.name)))
    snap = [s for s in steps if s > 0 and s % a.every == 0]
    guess = np.loadtxt(res / "0.string")
    final = np.loadtxt(res / "0_final_CV.string")[:, 1:]   # drop the s column
    ncv = guess.shape[1]
    nodes = np.arange(1, guess.shape[0] + 1)

    cmap = LinearSegmentedColormap.from_list("time", st.BLUE_RAMP)
    norm = Normalize(0, max(snap) * a.dt)

    fig, axs = plt.subplots(2, 4, figsize=(13, 5.6), sharex=True)
    for k, ax in enumerate(axs.flat[:ncv]):
        ax.plot(nodes, guess[:, k], color=st.NEUTRAL, lw=1.5, ls="--", label="initial guess (0.string)")
        for s in snap:
            ax.plot(nodes, np.loadtxt(res / f"{s}.string")[:, k], color=cmap(norm(s * a.dt)), lw=1)
        ax.plot(nodes, final[:, k], color=st.TEXT, lw=2, label="converged (0_final_CV.string)")
        ax.set_title(st.CV_NAMES[k], fontsize=10)
        ax.set_ylabel("Å" if k < 6 else "Å (signed)", fontsize=9)
    for ax in axs[1]:
        ax.set_xlabel("string node")
    # last panel: legend + colour bar for time
    leg = axs.flat[-1]
    leg.axis("off")
    h, l = axs.flat[0].get_legend_handles_labels()
    leg.legend(h, l, loc="upper left", fontsize=9.5)
    cax = leg.inset_axes([0.05, 0.3, 0.85, 0.08])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_label(f"string snapshot time (ps), every {a.every * a.dt:g} ps", fontsize=9)
    fig.suptitle("Evolution of the string in CV space", x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    st.savefig(fig, "string_evolution.png", a.out)


if __name__ == "__main__":
    main()
