"""
Publication-style MD plot generator (single replicate).

Usage:
    python plot_publication_style.py

Just edit the CONFIG block below to point at your .dat file and set labels.
Produces both a .png (for drafts/slides) and a .pdf (vector, for journal submission).
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

# ============================================================
# CONFIG — edit this block for your data
# ============================================================
DATA_FILE   = "rmsd.dat"                  # path to your .dat file (2 columns: x, y)
OUT_NAME    = "rmsd"                 # output filename (no extension)

X_LABEL     = "Time (ns)"                    # e.g. "Time (ns)" or "Residue Number"
Y_LABEL     = r"RMSF ($\mathrm{\AA}$)"            # e.g. RMSD, RMSF, or "Contacts (n)"
CORNER_LABEL = "Claudin-19 / C-CPE (3X29), POPC"  # boxed/underlined label, top-left of plot

LINE_COLOR  = "red"                               # single-replicate line color
X_LIMITS    = None                                # e.g. (0, 190) or None for auto
Y_LIMITS    = None                                # e.g. (0, 5) or None for auto
X_SCALE     = 1                                   # divide raw x-values by this (e.g. 1000 to
                                                   # convert ps -> ns, or frame index -> ns).
                                                   # Set to 1 for no scaling.
X_TICK_INTERVAL       = 20                        # major tick every N residues (or time units).
                                                   # Set to None to let matplotlib auto-choose.
X_MINOR_TICK_INTERVAL = 5                         # minor tick every N residues (small unlabeled
                                                   # hash marks). Set to None to disable.

# If your .dat file has a header/comment lines (starting with # or @, common in
# GROMACS output), np.loadtxt with comments="#" and skipping "@" lines handles it.
# ============================================================


def load_dat(path):
    """Load a 2-column whitespace-separated .dat file, skipping comment/header lines
    (handles GROMACS-style files that start metadata lines with '@' or '#')."""
    x, y = [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("#", "@")):
                continue
            parts = line.split()
            x.append(float(parts[0]))
            y.append(float(parts[1]))
    return np.array(x), np.array(y)


def make_plot(x, y, out_name):
    plt.rcParams.update({
        "font.size": 12,
        "font.family": "serif",
        "axes.linewidth": 1.3,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.major.size": 6,
        "ytick.major.size": 6,
    })

    fig, ax = plt.subplots(figsize=(7, 4.5), dpi=300)
    ax.plot(x, y, color=LINE_COLOR, linewidth=0.8)

    ax.set_xlabel(X_LABEL, fontsize=13)
    ax.set_ylabel(Y_LABEL, fontsize=13)
    if X_LIMITS:
        ax.set_xlim(*X_LIMITS)
    else:
        ax.set_xlim(x.min(), x.max())
    if Y_LIMITS:
        ax.set_ylim(*Y_LIMITS)

    if X_TICK_INTERVAL:
        ax.xaxis.set_major_locator(MultipleLocator(X_TICK_INTERVAL))
    if X_MINOR_TICK_INTERVAL:
        ax.xaxis.set_minor_locator(MultipleLocator(X_MINOR_TICK_INTERVAL))
        ax.tick_params(which="minor", direction="in", length=3)

    # Corner label with underline (matplotlib mathtext doesn't support \underline,
    # so we draw a manual line beneath the text instead)
    t_obj = ax.text(0.03, 0.93, CORNER_LABEL, transform=ax.transAxes,
                     fontsize=12, va="top")
    fig.canvas.draw()
    bbox = t_obj.get_window_extent(renderer=fig.canvas.get_renderer())
    bbox_ax = bbox.transformed(ax.transAxes.inverted())
    ax.plot([bbox_ax.x0, bbox_ax.x1], [bbox_ax.y0 - 0.02, bbox_ax.y0 - 0.02],
            transform=ax.transAxes, color="black", linewidth=1)

    fig.tight_layout()
    fig.savefig(f"{out_name}.png")
    fig.savefig(f"{out_name}.pdf")
    plt.close(fig)
    print(f"Saved {out_name}.png and {out_name}.pdf")


if __name__ == "__main__":
    x, y = load_dat(DATA_FILE)
    x = x / X_SCALE
    make_plot(x, y, OUT_NAME)