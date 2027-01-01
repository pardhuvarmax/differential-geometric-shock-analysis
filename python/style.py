"""Shared plot style. PDF figures go to figures/pdf/ (or to $FIG_DIR), PNG versions one level up."""

import os

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
FIG = os.environ.get("FIG_DIR", ROOT + "/figures/pdf")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np

plt.rcParams.update(
    {
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage{mathpazo}\usepackage{amsmath}\usepackage{bm}",
        "font.family": "serif",
        "font.size": 9.5,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#e4e4e0",
        "grid.linewidth": 0.5,
        "axes.axisbelow": True,
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "lines.linewidth": 1.5,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "axes.titlesize": 9.5,
        "figure.dpi": 110,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
    }
)
NAVY = "#1f4e79"
RED = "#b8352a"
TEAL = "#1b8a7a"
GOLD = "#c98a12"
GREY = "#6b6b6b"
PURP = "#6d4a94"
SC = {
    "first": (GREY, ":", "first order"),
    "muscl": (NAVY, "-", "MUSCL"),
    "wenoz": (TEAL, "-.", "WENO5-Z"),
    "teno": (RED, "--", "TENO5"),
}


def save(f, n, **k):
    """PDF in figures/pdf and PNG in figures"""
    os.makedirs(FIG, exist_ok=True)
    f.savefig(FIG + "/" + n + ".pdf", **k)
    f.savefig(os.path.join(FIG, "..", n + ".png"), dpi=170, **k)
    plt.close(f)
