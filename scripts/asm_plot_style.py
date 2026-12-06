"""Shared plotting style for the ASM tutorial figures (matplotlib only).

Every plotting script in this folder imports this module, so all figures share
the same fonts, colours and CV colour code (the same as figures/cv_definition.png).
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # no display needed (works on clusters / WSL)
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]  # repository root
RESULTS = ROOT / "results"
WHAM = ROOT / "wham"
FIGURES = ROOT / "figures"

TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"
NEUTRAL = "#b3b3b3"

# One colour per collective variable (validated categorical palette, fixed order)
CV_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
CV_NAMES = [
    "CV1  d(O$_{Glu286}$–H$_w$)",
    "CV2  d(H$_w$–O$_w$)",
    "CV3  d(O$_w$–P$_\\gamma$)",
    "CV4  d(P$_\\gamma$–O$_{\\beta\\gamma}$)",
    "CV5  d(Mg–O$_\\gamma$)",
    "CV6  d(H$_w$–O$_\\gamma$)",
    "CV7  P$_\\gamma$ pyramidalization",
]
# Sequential (single-hue) ramp, light -> dark, used for "time" encodings
BLUE_RAMP = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd",
             "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
ACCENT = "#257de0"
ACCENT2 = "#f47230"

S_LABEL = "s  (amu$^{1/2}$ Å)"
KCAL = "kcal·mol$^{-1}$"


def apply_style():
    plt.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "font.size": 10.5,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelcolor": TEXT,
        "axes.edgecolor": NEUTRAL,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "xtick.color": TEXT2,
        "ytick.color": TEXT2,
        "text.color": TEXT,
        "lines.linewidth": 2.0,
        "legend.frameon": False,
        "legend.fontsize": 9.5,
    })


def ramp(n):
    """n colours sampled along the sequential blue ramp (light -> dark)."""
    if n == 1:
        return [BLUE_RAMP[-1]]
    idx = [round(i * (len(BLUE_RAMP) - 1) / (n - 1)) for i in range(n)]
    return [BLUE_RAMP[i] for i in idx]


def savefig(fig, name, out_dir=None):
    out_dir = Path(out_dir) if out_dir else FIGURES
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / name
    fig.savefig(path, facecolor="white")
    print(f"saved {path}")
    return path


def end_labels(ax, x, ys, labels, min_gap=None, **kw):
    """Direct labels at the right end of lines, nudged apart so they never overlap."""
    import numpy as np
    ys = np.asarray(ys, float)
    if min_gap is None:
        lo, hi = ax.get_ylim()
        min_gap = 0.045 * (hi - lo)
    order = np.argsort(ys)
    placed = ys[order].copy()
    for i in range(1, len(placed)):
        placed[i] = max(placed[i], placed[i - 1] + min_gap)
    placed -= max(0, (placed[-1] - ys[order][-1]) / 2)  # recentre the stack
    for k, yv in zip(order, placed):
        ax.text(x, yv, labels[k], va="center", fontsize=9, color=TEXT, **kw)
