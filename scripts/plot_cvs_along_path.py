#!/usr/bin/env python3
"""Mechanism plot: PMF (top) and CV values along the converged string (bottom).

top    : WHAM PMF (wham/PMF) with the stationary points labelled
bottom : value of every CV at each string node, from results/0_final_CV.string
         (column 1 = path coordinate s of the node, columns 2.. = CVs)

Reading the CVs at the stationary points tells you which bonds break and form
at each step of the reaction.

Usage:  python scripts/plot_cvs_along_path.py
"""
import argparse

import numpy as np
import matplotlib.pyplot as plt

import asm_plot_style as st
import asm_io


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=st.RESULTS)
    ap.add_argument("--wham", default=st.WHAM / "PMF")
    ap.add_argument("--min-count", type=int, default=1000)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    st.apply_style()
    from pathlib import Path
    res = Path(a.results)

    # converged string: s and CV values of every node
    string = np.loadtxt(res / "0_final_CV.string")
    s_nodes, cvs = string[:, 0], string[:, 1:]
    ncv = cvs.shape[1]

    sw, Fw, _ = asm_io.read_wham(a.wham)
    pts = asm_io.stationary_points(sw, Fw)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.5, 8), sharex=True,
                                   gridspec_kw=dict(height_ratios=[1, 1.5], hspace=0.12))
    ax1.plot(sw, Fw, color=st.ACCENT)
    for lab, s0, F0 in pts:
        ax1.annotate(f"{lab} ({F0:.1f})", (s0, F0), xytext=(0, 8 if lab.startswith("TS") else -16),
                     textcoords="offset points", ha="center", fontsize=9)
    ax1.set_ylabel(f"ΔG ({st.KCAL})")
    ax1.set_ylim(Fw.min() - 2.5, Fw.max() + 2.5)
    ax1.set_title("PMF (WHAM)")

    for k in range(ncv):
        ax2.plot(s_nodes, cvs[:, k], color=st.CV_COLORS[k], lw=2, label=st.CV_NAMES[k])
    ax2.set_xlim(s_nodes.min() - 0.2, s_nodes.max() + 0.8)
    st.end_labels(ax2, s_nodes[-1] + 0.12, cvs[-1], [f"CV{k + 1}" for k in range(ncv)])
    ax2.set_ylabel("CV value along the string (Å)")
    ax2.set_title("Collective variables at the string nodes (0_final_CV.string)")
    for ax in (ax1, ax2):
        for lab, s0, _ in pts:
            ax.axvline(s0, color=st.TEXT2, lw=0.9, ls=":")
    ax2.set_xlabel(st.S_LABEL)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=9)

    print("CV values of the string node closest to each stationary point:")
    for lab, s0, F0 in pts:
        i = np.argmin(abs(s_nodes - s0))
        vals = "  ".join(f"CV{k + 1}={cvs[i, k]:5.2f}" for k in range(ncv))
        print(f"{lab:4s} node {i + 1:2d} (s={s_nodes[i]:5.2f}) ΔG={F0:5.1f} | {vals}")
    st.savefig(fig, "cvs_along_path.png", a.out)


if __name__ == "__main__":
    main()
