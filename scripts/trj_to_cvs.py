#!/usr/bin/env python3
"""Extract CV values (ASM CVs file) from an Amber trajectory and print their average.

Needs only numpy + scipy (scipy reads the NetCDF trajectory), so it runs with the Python shipped with
Amber 24 ($AMBERHOME/miniconda/bin/python3). Command line:

    trj_to_cvs.py CVs_file trj_file top [first] [last]

  trj_file : Amber NetCDF trajectory (.nc) or a single ASCII restart (.rst7/.rst)
  top      : topology (only used to check the atom count)
  first, last : 1-based frame range (inclusive)

Output: one line per frame with the CV values ('{:13.5e}' format), then 'AVERAGE:' and the mean.

CV definitions (identical to the ASM code in sander; checked against the CV values that sander writes):
  BOND     distance between atoms 1-2 (A)
  ANGLE    angle 1-2-3 (deg)
  DIHEDRAL dihedral 1-2-3-4 (deg)
  PPLANE   signed distance (A) of atom 1 from the plane of atoms 2, 3, 4, with the normal
           n = (x3 - x2) x (x4 - x2).
Multi-centre CVs (MBOND, ...) are not supported (not used here).
"""
import argparse
import re
import sys

import numpy as np


def read_cvs(filename):
    txt = open(filename).read()
    cvs = []
    for block in re.findall(r"\$COLVAR(.*?)\$END", txt, flags=re.S):
        kind = re.search(r'COLVAR_type\s*=\s*["\']?(\w+)', block).group(1).upper()
        atoms = [int(x) for x in re.search(r"atoms\s*=\s*([\d,\s]+)", block).group(1).replace(",", " ").split()]
        if kind not in ("BOND", "ANGLE", "DIHEDRAL", "PPLANE"):
            sys.exit(f"CV type {kind} not supported")
        cvs.append((kind, atoms))
    n_declared = int(txt.split()[0])
    if n_declared != len(cvs):
        sys.exit(f"CVs file declares {n_declared} CVs but defines {len(cvs)}")
    return cvs


def cv_values(xyz, cvs):
    """xyz: (nframes, natoms, 3) in Angstrom -> (nframes, ncv)"""
    out = []
    for kind, at in cvs:
        p = [xyz[:, i - 1, :] for i in at]
        if kind == "BOND":
            v = np.linalg.norm(p[0] - p[1], axis=-1)
        elif kind == "ANGLE":
            a, b = p[0] - p[1], p[2] - p[1]
            c = np.sum(a * b, -1) / np.linalg.norm(a, axis=-1) / np.linalg.norm(b, axis=-1)
            v = np.degrees(np.arccos(np.clip(c, -1, 1)))
        elif kind == "DIHEDRAL":
            b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
            b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
            v0 = b0 - np.sum(b0 * b1n, -1, keepdims=True) * b1n
            w = b2 - np.sum(b2 * b1n, -1, keepdims=True) * b1n
            v = np.degrees(np.arctan2(np.sum(np.cross(b1n, v0) * w, -1), np.sum(v0 * w, -1)))
        else:  # PPLANE
            n = np.cross(p[2] - p[1], p[3] - p[1])
            n /= np.linalg.norm(n, axis=-1, keepdims=True)
            v = np.sum((p[0] - p[1]) * n, -1)
        out.append(v)
    return np.array(out).T


def read_rst7(fname):
    with open(fname) as f:
        f.readline()
        natom = int(f.readline().split()[0])
        vals, need = [], 3 * natom
        for line in f:
            s = line.rstrip("\n")
            vals += [float(s[i:i + 12]) for i in range(0, len(s), 12) if s[i:i + 12].strip()]
            if len(vals) >= need:
                break
    return np.array(vals[:need]).reshape(1, natom, 3)


def read_nc(fname):
    from scipy.io import netcdf_file
    with netcdf_file(fname, "r", mmap=False) as nc:
        return np.array(nc.variables["coordinates"][:], dtype=float)


def natom_prmtop(fname):
    with open(fname) as f:
        for line in f:
            if line.startswith("%FLAG POINTERS"):
                f.readline()
                return int(f.readline().split()[0])
    return None


def load_trj(fname):
    if fname.endswith(".nc") or fname.endswith(".ncrst"):
        return read_nc(fname)
    return read_rst7(fname)


def main():
    ap = argparse.ArgumentParser(description="Extract CV values from a trajectory")
    ap.add_argument("cvs_file", help="CVs file")
    ap.add_argument("trj_file", help="Amber NetCDF trajectory or ASCII restart")
    ap.add_argument("top", help="Topology file")
    ap.add_argument("first", type=int, nargs="?", default=1, help="Start frame (default: 1)")
    ap.add_argument("last", type=int, nargs="?", help="End frame (default: <last frame>)")
    a = ap.parse_args()

    cvs = read_cvs(a.cvs_file)
    xyz = load_trj(a.trj_file)
    nat = natom_prmtop(a.top)
    if nat is not None and nat != xyz.shape[1]:
        sys.exit(f"atom count mismatch: topology {nat}, trajectory {xyz.shape[1]}")
    xyz = xyz[a.first - 1:a.last]

    vals = cv_values(xyz, cvs)
    fmt = "{:13.5e}" * len(cvs)
    for row in vals:
        print(fmt.format(*row))
    print("\nAVERAGE:")
    print(fmt.format(*vals.mean(axis=0)))


if __name__ == "__main__":
    main()
