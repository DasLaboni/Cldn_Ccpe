"""Per-residue RMSF, Claudin-19 . C-CPE complex.

Layout follows the earlier figure; data source corrected to RMSF.dat
(the previous version plotted rmsf_residue.dat, which is not RMSF).

In : RMSF.dat   two columns: resid  rmsf(A)
Out: rmsf_claudin_ccpe.png
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

# --- self-contained publication styling (no external helper needed) ---
META_GREY = "#6E6E6E"


def apply_figure_style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.titlelocation": "left", "axes.titlepad": 8,
        "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300,
        "savefig.bbox": "tight", "legend.frameon": False,
    })

INFILE, OUTFILE = "RMSF.dat", "rmsf_claudin_ccpe.png"
SPLIT_LO, SPLIT_HI = 185, 203          # last CLDN residue / first C-CPE residue
CLDN_C, CPE_C = "#2E6DA4", "#C44E52"
CLDN_IFACE = {35, 39, 40, 41, 42, 150, 151, 152, 153, 159}
CPE_IFACE = {225, 227, 252, 256, 310, 311, 317}

apply_figure_style()

D = np.loadtxt(INFILE)
rid, v = D[:, 0].astype(int), D[:, 1]
cl, tx = rid <= SPLIT_LO, rid >= SPLIT_HI
ifc = np.isin(rid, sorted(CLDN_IFACE | CPE_IFACE))

fig, ax = plt.subplots(figsize=(11, 4.4))

ax.plot(rid[cl], v[cl], color=CLDN_C, lw=1.3,
        label=f"Claudin-19 ({rid[cl].min()}\u2013{rid[cl].max()})")
ax.plot(rid[tx], v[tx], color=CPE_C, lw=1.3,
        label=f"C-CPE toxin ({rid[tx].min()}\u2013{rid[tx].max()})")

ax.axvspan(SPLIT_LO, SPLIT_HI, color="0.88", zorder=0)
ax.plot(rid[ifc & cl], v[ifc & cl], "o", ms=4, color="#1F3A5F", zorder=5)
ax.plot(rid[ifc & tx], v[ifc & tx], "o", ms=4, color="#7A2E30", zorder=5)
ax.plot([], [], "o", ms=4, color="0.2", label="interface residue (contact hotspot)")

ax.set_ylim(0, 9.2)
ax.set_xlim(rid.min() - 3, rid.max() + 3)

# boundary annotation, placed inside the shaded band
ax.text((SPLIT_LO + SPLIT_HI) / 2, 8.9,
        f"protein\nboundary\n({SPLIT_LO+1}\u2013{SPLIT_HI-1}\nabsent)",
        ha="center", va="top", fontsize=6.5, color="0.35")

# the one feature worth naming: the mobile C-CPE loop
pk = int(rid[np.argmax(v)])
ax.annotate(f"C-CPE loop {pk-4}\u2013{pk+4}\n{v.max():.2f} \u00c5",
            xy=(pk, v.max()), xytext=(pk - 34, v.max() - 0.5),
            fontsize=6.5, color=CPE_C, ha="right", va="top",
            arrowprops=dict(arrowstyle="-", lw=0.7, color=CPE_C))

ax.axhline(np.median(v), color=META_GREY, lw=0.8, ls=(0, (4, 3)), zorder=1)
ax.text(rid.min() + 10, np.median(v) + 0.22, f"median {np.median(v):.2f} \u00c5",
        fontsize=6.5, color=META_GREY, ha="left", va="bottom")

ax.set_xlabel("Residue number")
ax.set_ylabel("RMSF (\u00c5)")
ax.set_title("Per-residue RMSF \u2014 Claudin-19 \u00b7 C-CPE complex")
ax.legend(loc="upper left", frameon=False, fontsize=7, handlelength=1.6)

fig.savefig(OUTFILE, dpi=300, bbox_inches="tight")

r = fig.canvas.get_renderer()
T = [(t, t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text)
     if t.get_text().strip() and t.get_visible()]
print("text overlaps:",
      [(a.get_text()[:20], b.get_text()[:20]) for i, (a, ba) in enumerate(T)
       for b, bb in T[i+1:] if ba.overlaps(bb)] or "none")
