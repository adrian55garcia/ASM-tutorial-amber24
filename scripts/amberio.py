"""Minimal readers for Amber prmtop and ASCII rst7 files (numpy only)."""
import numpy as np

def read_prmtop(fname, flags=("ATOM_NAME", "RESIDUE_LABEL", "RESIDUE_POINTER",
                              "ATOMIC_NUMBER", "MASS", "CHARGE")):
    data, cur, fmt = {}, None, None
    with open(fname) as f:
        for line in f:
            if line.startswith("%FLAG"):
                cur = line.split()[1]
                if cur in flags:
                    data[cur] = []
                continue
            if line.startswith("%FORMAT"):
                fmt = line[line.index("(") + 1:line.index(")")]
                continue
            if cur in flags:
                if "a" in fmt:
                    w = int(fmt.split("a")[1])
                    s = line.rstrip("\n")
                    data[cur] += [s[i:i + w].strip() for i in range(0, len(s), w) if s[i:i + w].strip()]
                elif "I" in fmt:
                    w = int(fmt.split("I")[1])
                    s = line.rstrip("\n")
                    data[cur] += [int(s[i:i + w]) for i in range(0, len(s), w) if s[i:i + w].strip()]
                else:  # E format
                    data[cur] += [float(x) for x in line.split()]
    natom = len(data["ATOM_NAME"])
    ptr = data["RESIDUE_POINTER"] + [natom + 1]
    resid = np.zeros(natom, int)
    resname = np.empty(natom, dtype=object)
    for r in range(len(data["RESIDUE_LABEL"])):
        resid[ptr[r] - 1:ptr[r + 1] - 1] = r + 1
        resname[ptr[r] - 1:ptr[r + 1] - 1] = data["RESIDUE_LABEL"][r]
    data["resid"], data["resname"] = resid, resname
    return data

def read_rst7(fname):
    with open(fname) as f:
        f.readline()
        natom = int(f.readline().split()[0])
        vals = []
        need = 3 * natom
        for line in f:
            s = line.rstrip("\n")
            vals += [float(s[i:i + 12]) for i in range(0, len(s), 12) if s[i:i + 12].strip()]
            if len(vals) >= need:
                break
    return np.array(vals[:need]).reshape(natom, 3)

ELEMENTS = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 12: "Mg", 15: "P",
            16: "S", 17: "Cl", 19: "K", 20: "Ca", 25: "Mn", 30: "Zn"}

def write_pdb(fname, top, xyz, idx, model=None, mode="w", resid_offset=None):
    """Write the atoms with 0-based indices `idx` to a PDB file.

    top: dict from read_prmtop, xyz: (natom, 3) array.
    model: if given, wrap atoms in MODEL/ENDMDL records (multi-model PDB).
    """
    lines = []
    if model is not None:
        lines.append(f"MODEL     {model:4d}")
    for n, i in enumerate(idx, start=1):
        name = top["ATOM_NAME"][i]
        el = ELEMENTS.get(top["ATOMIC_NUMBER"][i], name[0])
        # PDB convention: 4-char names start in col 13, shorter ones in col 14
        aname = name if len(name) == 4 else " " + name.ljust(3)
        resn = str(top["resname"][i])[:3]
        resi = int(top["resid"][i]) % 10000
        rec = "ATOM  " if resn not in ("WAT", "MG", "Na+", "Cl-", "ATP") else "HETATM"
        x, y, z = xyz[i]
        lines.append(f"{rec}{(i + 1) % 100000:5d} {aname}{' '}{resn:>3s} A{resi:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {el:>2s}")
    lines.append("ENDMDL" if model is not None else "END")
    with open(fname, mode) as f:
        f.write("\n".join(lines) + "\n")
