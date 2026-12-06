#!/usr/bin/env python3
"""Sort the final replica structures by string node.

Because of replica exchange, replica i (file <i>.rst) does not necessarily end
on node i. The last line of results/plot_final.REX (or plot.REX if you stopped
during the string stage) gives, for every replica, the node it occupies:

    <step>  node_of_replica_1  node_of_replica_2  ...

This script copies <i>.rst -> sorted/<node>.rst so that sorted/1.rst is the
reactant end of the string and sorted/<N>.rst the product end.

Usage (from the folder where the string was run):
  python /path/to/scripts/sort_structures.py [--rex results/plot_final.REX] [--ext rst]
"""
import argparse
import shutil
from pathlib import Path

import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rex", default="results/plot_final.REX")
    ap.add_argument("--src", default=".", help="folder with the <replica>.rst files")
    ap.add_argument("--dst", default="sorted")
    ap.add_argument("--ext", default="rst")
    ap.add_argument("--dry-run", action="store_true", help="only print the mapping")
    a = ap.parse_args()

    last = np.loadtxt(a.rex, ndmin=2)[-1]
    step, nodes = int(last[0]), last[1:].astype(int)
    print(f"mapping taken from step {step} of {a.rex}")
    dst = Path(a.dst)
    if not a.dry_run:
        dst.mkdir(exist_ok=True)
    for replica, node in enumerate(nodes, start=1):
        src = Path(a.src) / f"{replica}.{a.ext}"
        target = dst / f"{node}.{a.ext}"
        if not src.exists():
            print(f"  replica {replica:3d} -> node {node:3d}   ({src} missing!)")
            continue
        print(f"  replica {replica:3d} -> node {node:3d}")
        if not a.dry_run:
            shutil.copy(src, target)


if __name__ == "__main__":
    main()
