#!/usr/bin/env python3
"""Plot the potential of mean force (PMF) along the path CV s.

Left : PMF computed by ASM itself with umbrella integration during the
       umbrella-sampling (final) stage, results/<step>_final.PMF (columns: s,
       N_bin, Pop_bin, Force, Force_CI, PMF, PMF_CI), after increasing amounts
       of sampling -> is the PMF converged?
Right: the same sampling integrated separately with the in-house WHAM
       (wham/PMF) compared with the last umbrella-integration PMF, with the
       stationary points of the WHAM profile labelled. If wham/half1/PMF and
       wham/half2/PMF exist (WHAM of the first and second half of the sampling),
       they are drawn as thin lines: a simple convergence check.

Usage:  python scripts/plot_pmf.py [--every 20000] [--normalized]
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
    ap.add_argument("--every", type=int, default=20000, help="plot one on-the-fly PMF every N steps")
    ap.add_argument("--dt", type=float, default=0.001)
    ap.add_argument("--min-count", type=int, default=1000,
                    help="hide ASM bins with fewer samples than this (noisy edges)")
    ap.add_argument("--normalized", action="store_true",
                    help="x axis as RC = (s - smin)/(smax - smin), as in the paper")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    st.apply_style()

    files = asm_io.numbered_files(a.results, r"(\d+)_final\.PMF")
    last_step, last_file = files[-1]
    sel = [(s, f) for s, f in files if s % a.every == 0 and s != last_step] + [files[-1]]

    sw, Fw, _ = asm_io.read_wham(a.wham)    # reactant minimum = 0
    smin, smax = sw.min(), sw.max()
    X = (lambda s: (s - smin) / (smax - smin)) if a.normalized else (lambda s: s)
    xlabel = "reaction coordinate (normalized s)" if a.normalized else st.S_LABEL

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.4))
    cols = st.ramp(len(sel))
    for (step, f), c in zip(sel, cols):
        d = asm_io.read_asm_table(f)
        m = d["N_bin"] >= a.min_count
        F = d["PMF"] - d["PMF"][m & (d["s"] < 1.5)].min()
        ax1.plot(X(d["s"][m]), F[m], color=c, lw=1.6 if f is not last_file else 2.4,
                 label=f"{step * a.dt:.0f} ps")
    ax1.set_title("ASM PMF (umbrella integration)")
    ax1.set_xlabel(xlabel); ax1.set_ylabel(f"ΔG ({st.KCAL})")
    ax1.legend(title="sampling time per node", ncol=2, loc="upper left", fontsize=8.5, title_fontsize=9)

    d = asm_io.read_asm_table(last_file)
    m = d["N_bin"] >= a.min_count
    Fa = d["PMF"] - d["PMF"][m & (d["s"] < 1.5)].min()
    from pathlib import Path
    for k, ls in (("half1", ":"), ("half2", "-.")):
        f = Path(a.wham).parent / k / "PMF"
        if f.exists():
            sh, Fh, _ = asm_io.read_wham(f)
            ax2.plot(X(sh), Fh, color=st.ACCENT, lw=0.9, ls=ls,
                     label=f"WHAM, {'first' if k == 'half1' else 'second'} half")
    ax2.plot(X(sw), Fw, color=st.ACCENT, label="WHAM (all sampling)")
    ax2.plot(X(d["s"][m]), Fa[m], color=st.ACCENT2, lw=1.4, ls="--",
             label=f"umbrella integration ({last_step * a.dt:.0f} ps)")
    for lab, s0, F0 in asm_io.stationary_points(sw, Fw):
        ax2.plot(X(s0), F0, "o", ms=6, color=st.TEXT, zorder=5)
        dy = 0.9 if lab.startswith("TS") else -1.5
        ax2.annotate(f"{lab}\n{F0:.1f}", (X(s0), F0), xytext=(0, 14 if dy > 0 else -26),
                     textcoords="offset points", ha="center", fontsize=9, color=st.TEXT,
                     bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=6)
        print(f"{lab:4s} s = {s0:6.2f}  ΔG = {F0:5.1f} kcal/mol")
    ax2.set_title("Umbrella integration vs WHAM")
    ax2.set_xlabel(xlabel); ax2.set_ylabel(f"ΔG ({st.KCAL})")
    ax2.legend(loc="upper right")
    ax2.set_ylim(min(-4.0, ax2.get_ylim()[0]), max(Fw) + 4.5)
    fig.tight_layout()
    st.savefig(fig, "pmf.png" if not a.normalized else "pmf_normalized.png", a.out)


if __name__ == "__main__":
    main()
