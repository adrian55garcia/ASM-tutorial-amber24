"""Readers for the ASM / WHAM output files used in the tutorial (numpy only)."""
from pathlib import Path
import re

import numpy as np


def read_asm_table(fname):
    """Read an ASM *.PMF, *_CV.PMF or *.force file.

    These files have a header line with column names, a line of dashes and then
    the data. Returns a dict {column_name: 1-D array}.
    """
    with open(fname) as f:
        header = f.readline()
        f.readline()  # ------
        data = np.loadtxt(f, ndmin=2)
    # column names may contain spaces, e.g. "Force_CI (95%)"
    names = re.findall(r"\S+(?: \(95%\))?", header.strip())
    if len(names) != data.shape[1]:
        names = [f"col{i}" for i in range(data.shape[1])]
    return {n: data[:, i] for i, n in enumerate(names)}


def read_wham(fname, min_count=500, zero_below=1.5):
    """Read the output of the in-house WHAM (scripts/wham.f90) -> (s, F, Nb).

    Lines starting with '#' are comments (convergence, barrier height). Data
    columns: number of samples in the bin (Nb), bin centre (s), PMF (kcal/mol).
    Bins with fewer than min_count samples (the poorly sampled edges) are dropped,
    and the profile is shifted so that its minimum for s < zero_below (the
    reactant basin) is zero. (wham.f90 sets its own zero ignoring the first 10
    bins, which can miss the reactant minimum.)
    """
    rows = [l.split() for l in open(fname) if l.strip() and not l.startswith("#")]
    d = np.array(rows, float)
    d = d[d[:, 0] >= min_count]
    s, F = d[:, 1], d[:, 2]
    return s, F - F[s < zero_below].min(), d[:, 0]


def numbered_files(folder, pattern):
    """Return [(step, path), ...] sorted by step for files like '<step>_final.PMF'.

    pattern is a regex with one group capturing the step, e.g. r"(\\d+)_final\\.PMF".
    """
    out = []
    for p in Path(folder).iterdir():
        m = re.fullmatch(pattern, p.name)
        if m:
            out.append((int(m.group(1)), p))
    return sorted(out)


# Windows (in s, amu^1/2 Å) where each stationary point of THIS profile is searched.
# kind = "min" or "max". Adapt them if you use the scripts with another system.
DEFAULT_STATIONARY = [
    ("R", "min", -1.0, 1.5),
    ("TS1", "max", 3.0, 5.5),
    ("INT", "min", 6.0, 8.5),
    ("TS2", "max", 9.0, 10.5),
    ("P", "min", 11.5, 99.0),
]


def stationary_points(s, F, windows=DEFAULT_STATIONARY):
    """Locate minima / maxima of F(s) inside the given windows.

    Returns a list of (label, s_value, F_value).
    """
    pts = []
    for label, kind, lo, hi in windows:
        m = (s >= lo) & (s <= hi)
        if not m.any():
            continue
        i = np.argmin(F[m]) if kind == "min" else np.argmax(F[m])
        pts.append((label, float(s[m][i]), float(F[m][i])))
    return pts


def read_final_dat(fname, usecols=None):
    """Read an ASM results/<node>_final.dat file (plain or .gz).

    Line 1 (window parameters): K_s  s0  K_z  z0
        K_s : force constant of the umbrella along s (kcal mol-1 amu-1 A-2)
        s0  : centre of the window (position of the node along the path)
        K_z : force constant of the wall on z, the distance from the path (z0 = 0)
    Every other line is one MD step (1 fs here) with 2 + 3*nCV columns:
        s, z, CV_1..CV_n (instantaneous), CV_1..CV_n of the node (reference
        point on the string), and n columns with the string-update term
        (only meaningful during the string optimisation).
    Returns (header, data) with data[:, 0] = s and data[:, 1] = z.
    """
    import gzip
    opener = gzip.open if str(fname).endswith(".gz") else open
    with opener(fname, "rt") as f:
        header = np.array(f.readline().split(), float)
        data = np.loadtxt(f, usecols=usecols, ndmin=2)
    return header, data
