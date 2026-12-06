#!/usr/bin/env python3
"""Umbrella sampling along the path CV: what each window actually sampled.

Reads results/<node>_final.dat.gz (or plain .dat), written by ASM during the
PMF stage. Line 1 holds the window parameters (K_s, s0, K_z, z0); every other
line is one MD step whose first two columns are s (progress along the path) and
z (distance from the path). See asm_io.read_final_dat for the full format.

Left : histogram of s in every window. Neighbouring windows must overlap for
       umbrella integration or WHAM to connect them.
Right: distance from the path z in every window (median and 5-95 % range).

Usage:  python scripts/plot_sampling.py [--stride 10]
"""
import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

import asm_plot_style as st
import asm_io


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=st.RESULTS)
    ap.add_argument("--nodes", type=int, default=90)
    ap.add_argument("--stride", type=int, default=10, help="use one MD step every N")
    ap.add_argument("--bins", type=int, default=400)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    st.apply_style()
    res = Path(a.results)

    windows = []
    for n in range(1, a.nodes + 1):
        f = res / f"{n}_final.dat.gz"
        if not f.exists():
            f = res / f"{n}_final.dat"
        if not f.exists():
            print(f"  node {n}: no _final.dat file, skipped")
            continue
        head, d = asm_io.read_final_dat(f, usecols=(0, 1))
        windows.append((n, head, d[::a.stride]))
    print(f"read {len(windows)} windows, {len(windows[0][2])} samples each (stride {a.stride})")

    smin = min(w[2][:, 0].min() for w in windows)
    smax = max(w[2][:, 0].max() for w in windows)
    edges = np.linspace(smin, smax, a.bins + 1)
    mid = 0.5 * (edges[1:] + edges[:-1])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 4.2), gridspec_kw=dict(width_ratios=[1.6, 1]))
    cols = st.ramp(len(windows))
    total = np.zeros(a.bins)
    for (n, head, d), c in zip(windows, cols):
        h, _ = np.histogram(d[:, 0], bins=edges, density=True)
        total += h
        ax1.plot(mid, h, color=c, lw=0.9)
    ax1.set_title("Distribution of s in each umbrella window")
    ax1.set_xlabel(st.S_LABEL)
    ax1.set_ylabel("probability density")
    ax1.set_xlim(smin, smax)
    gap = mid[total == 0]
    print("bins without any sample inside the sampled range:", len(gap))

    s0 = np.array([w[1][1] for w in windows])
    zq = np.array([np.percentile(w[2][:, 1], [5, 50, 95]) for w in windows])
    ax2.fill_between(s0, zq[:, 0], zq[:, 2], color=st.ACCENT, alpha=0.2, lw=0, label="5-95 %")
    ax2.plot(s0, zq[:, 1], color=st.ACCENT, label="median")
    ax2.set_title("Distance from the path z")
    ax2.set_xlabel("window centre s$_0$  (amu$^{1/2}$ Å)")
    ax2.set_ylabel("z  (amu$^{1/2}$ Å)")
    ax2.legend(loc="upper left")
    ax2.text(0.98, 0.95, f"K_s = {np.median([w[1][0] for w in windows]):.0f} (median), "
             f"K_z = {windows[0][1][2]:.0f}", transform=ax2.transAxes, ha="right", va="top",
             fontsize=8.5, color=st.TEXT2)
    fig.tight_layout()
    st.savefig(fig, "sampling.png", a.out)


if __name__ == "__main__":
    main()
