#!/usr/bin/env python3
"""Check the sorted node structures and extract active-site PDB files.

After the run, the restart file of each replica (<replica>.rst) is copied to
sorted/<node>.rst using the last line of results/plot_final.REX (see
sort_structures.py). This script

 1. computes the 7 CVs of every sorted/<node>.rst and compares them with the
    converged string (results/0_final_CV.string) -> verifies the sorting;
 2. writes active-site PDB files (residues within --cutoff Å of P-gamma, plus
    nearby waters) for the stationary points of the PMF;
 3. writes a multi-model PDB with the active site of every node, i.e. a
    "movie" of the reaction along the string (open it in VMD/PyMOL/ChimeraX).

Only numpy is needed (no AmberTools). The CV atom indices are read from setup/CVs.

Usage:
  python scripts/extract_structures.py --sorted /path/to/sorted \
         [--prmtop setup/ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop]
"""
import argparse
import re
from pathlib import Path

import numpy as np

import amberio
import asm_io
import asm_plot_style as st

ROOT = st.ROOT


def read_cv_atoms(cv_file):
    """Return [(type, [atom indices, 1-based]), ...] from an ASM CVs file."""
    txt = Path(cv_file).read_text()
    out = []
    for block in re.findall(r"\$COLVAR(.*?)\$END", txt, flags=re.S):
        typ = re.search(r'COLVAR_type\s*=\s*"(\w+)"', block).group(1)
        atoms = [int(x) for x in re.search(r"atoms\s*=\s*([\d,\s]+)", block).group(1).replace(",", " ").split()]
        out.append((typ, atoms))
    return out


def compute_cvs(xyz, cvdefs):
    vals = []
    for typ, at in cvdefs:
        p = [xyz[i - 1] for i in at]
        if typ == "BOND":
            vals.append(np.linalg.norm(p[0] - p[1]))
        elif typ == "PPLANE":  # signed distance of atom 1 to the plane of atoms 2-4
            n = np.cross(p[2] - p[1], p[3] - p[1])
            vals.append(np.dot(p[0] - p[1], n / np.linalg.norm(n)))
        else:
            vals.append(np.nan)
    return np.array(vals)


def residue_selection(top, xyz, center, cutoff, keep_atoms=()):
    """Whole residues (no bulk water/ions) with any atom within cutoff of center,
    plus waters whose oxygen is within cutoff - 2 Å, plus keep_atoms (0-based)."""
    resn, resid = top["resname"], top["resid"]
    d = np.linalg.norm(xyz - center, axis=1)
    solvent = np.isin(resn, ["WAT", "Na+", "Cl-", "K+"])
    close_res = np.unique(resid[(d < cutoff) & ~solvent])
    sel = np.isin(resid, close_res)
    wat_O = (resn == "WAT") & (np.array(top["ATOM_NAME"]) == "O") & (d < cutoff - 2.0)
    sel |= np.isin(resid, resid[wat_O])
    sel[list(keep_atoms)] = True
    sel |= np.isin(resid, resid[list(keep_atoms)]) if len(keep_atoms) else False
    return np.where(sel)[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sorted", required=True, help="folder with <node>.rst files sorted by node")
    ap.add_argument("--ext", default="rst", help="extension of the structure files (rst or rst7)")
    ap.add_argument("--prmtop", default=ROOT / "setup" / "ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop")
    ap.add_argument("--cvs", default=ROOT / "setup" / "CVs")
    ap.add_argument("--string", default=st.RESULTS / "0_final_CV.string")
    ap.add_argument("--wham", default=st.WHAM / "PMF")
    ap.add_argument("--cutoff", type=float, default=8.0, help="Å around P-gamma for the PDB files")
    ap.add_argument("--movie-cutoff", type=float, default=6.5)
    ap.add_argument("--out", default=ROOT / "structures")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(exist_ok=True)

    top = amberio.read_prmtop(a.prmtop)
    cvdefs = read_cv_atoms(a.cvs)
    string = np.loadtxt(a.string)
    s_nodes, ref = string[:, 0], string[:, 1:]
    nnodes = len(string)
    pg = cvdefs[2][1][1] - 1                      # P-gamma (2nd atom of CV3)
    cv_atoms = sorted({i - 1 for _, at in cvdefs for i in at})

    # 1. CVs of every sorted structure vs the converged string
    rows, structs = [], {}
    for node in range(1, nnodes + 1):
        f = Path(a.sorted) / f"{node}.{a.ext}"
        if not f.exists():
            print(f"node {node:2d}: {f.name} not found, skipped")
            continue
        xyz = amberio.read_rst7(f)
        structs[node] = xyz
        cv = compute_cvs(xyz, cvdefs)
        dist = np.linalg.norm(ref - cv, axis=1)       # distance to every node of the string
        rows.append([node, s_nodes[node - 1], int(np.argmin(dist)) + 1, np.abs(cv - ref[node - 1]).max(), *cv])
    rows = np.array(rows)
    hdr = ("node  s_node  closest_node  max|CV-CV_node|  " + "  ".join(f"CV{k + 1}" for k in range(len(cvdefs))))
    np.savetxt(out / "node_cv_check.dat", rows, header=hdr,
               fmt=["%4d", "%7.3f", "%4d", "%7.3f"] + ["%7.3f"] * len(cvdefs))
    off = np.abs(rows[:, 2] - rows[:, 0])
    print(f"\n{len(rows)} structures checked; median |closest node - node| = {np.median(off):.1f}; "
          f"max = {off.max():.0f}  (a correct sorting gives values of 0-2)")
    print(f"wrote {out / 'node_cv_check.dat'}")

    # 2. active-site PDBs at the stationary points of the PMF
    sw, Fw, _ = asm_io.read_wham(a.wham)
    for lab, s0, F0 in asm_io.stationary_points(sw, Fw):
        avail = np.array(sorted(structs))
        node = int(avail[np.argmin(abs(s_nodes[avail - 1] - s0))])
        xyz = structs[node]
        idx = residue_selection(top, xyz, xyz[pg], a.cutoff, cv_atoms)
        fname = out / f"{lab}_node{node:02d}_active_site.pdb"
        with open(fname, "w") as fh:
            fh.write(f"REMARK  {lab}: node {node}, s = {s_nodes[node - 1]:.2f} amu^1/2 A, "
                     f"WHAM dG = {F0:.1f} kcal/mol (DFTB3/MM)\n")
        amberio.write_pdb(fname, top, xyz, idx, mode="a")
        print(f"{lab:4s} -> node {node:2d}  {fname.name}  ({len(idx)} atoms)")

    # 3. multi-model PDB of the active site along the string (same atoms in every model)
    first = structs[min(structs)]
    idx = residue_selection(top, first, first[pg], a.movie_cutoff, cv_atoms)
    movie = out / "string_path_active_site.pdb"
    movie.write_text("REMARK  active site of every string node (model number = node)\n")
    for node in sorted(structs):
        amberio.write_pdb(movie, top, structs[node], idx, model=node, mode="a")
    print(f"wrote {movie.name}: {len(structs)} models x {len(idx)} atoms")


if __name__ == "__main__":
    main()
