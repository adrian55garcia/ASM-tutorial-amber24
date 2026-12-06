#!/usr/bin/env python3
"""Prepare the WHAM input from the ASM umbrella-sampling output.

For every node i ASM writes results/<i>_final.dat during the PMF stage (read as is
or gzipped, <i>_final.dat.gz). Its first line holds the window parameters
(K_s  s0  K_z  z0); every following line is one MD step and its FIRST column is
the value of the path CV s at that step.

Default (in-house WHAM, scripts/wham.f90): writes wham/<i>.dat with
    line 1        K_s  s0          (umbrella 1/2 K_s (s - s0)^2, as in ASM)
    other lines   s, one per MD step (one every --stride steps)
Then, from wham/:  ../scripts/wham.exe > PMF

--grossfield: input of Grossfield's WHAM instead: wham/<i>.dat with
"<sample> <s>" (default stride 100) and wham/meta "<i>.dat  s0  K_s".
Grossfield's program uses the same 1/2 K convention.

Options --first/--last keep only PMF-stage steps first..last (e.g. to check
convergence with the two halves of the sampling).

Usage:  python scripts/prepare_wham.py [--results results] [--out wham] [--stride 1]
"""
import argparse
import gzip
from pathlib import Path

import asm_plot_style as st


def open_final(res, i):
    f = Path(res) / f"{i}_final.dat"
    if f.exists():
        return open(f)
    g = Path(str(f) + ".gz")
    return gzip.open(g, "rt") if g.exists() else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=st.RESULTS)
    ap.add_argument("--out", default=st.WHAM)
    ap.add_argument("--stride", type=int, default=None, help="keep one step every N (default 1; 100 with --grossfield)")
    ap.add_argument("--first", type=int, default=1, help="first PMF-stage step to use")
    ap.add_argument("--last", type=int, default=10**12, help="last PMF-stage step to use")
    ap.add_argument("--grossfield", action="store_true", help="write input for Grossfield's WHAM")
    a = ap.parse_args()
    stride = a.stride or (100 if a.grossfield else 1)
    out = Path(a.out)
    out.mkdir(exist_ok=True)

    meta, n = [], 0
    for i in range(1, 10000):
        fh = open_final(a.results, i)
        if fh is None:
            break
        with fh:
            k, s0 = fh.readline().split()[:2]
            s = [line.split()[0] for step, line in enumerate(fh, start=1)
                 if a.first <= step <= a.last and (step - a.first) % stride == 0 and line.strip()]
        with open(out / f"{i}.dat", "w") as w:
            if a.grossfield:
                w.writelines(f"{j} {v}\n" for j, v in enumerate(s, start=1))
            else:
                w.write(f"{k} {s0}\n")
                w.writelines(f"{v}\n" for v in s)
        meta.append(f"{i}.dat {s0} {k}\n")
        n = i
    if a.grossfield:
        (out / "meta").write_text("".join(meta))
    print(f"wrote {n} windows to {out}/ ({len(s)} samples in the last one)")


if __name__ == "__main__":
    main()
