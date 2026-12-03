#!/usr/bin/env python3
"""
Plot claudin-19 x CPE residue contacts from contact_pairs.dat.

Produces TWO figures + one CSV:
  1. contact_heatmap.png    -- claudin residues (y) x CPE residues (x),
                               cells coloured by contact occupancy (% of frames).
  2. contact_pairs_top.png  -- horizontal bar chart of the top-N strongest
                               residue-residue contacts.
  3. contact_frequency_matrix.csv -- the underlying occupancy matrix.

Input file (TSV, produced by contact_occupancy.tcl):
    # occupancy%   frames   nframes   claudin_res   cpe_res
    99.84          19109    19139     TYR159        ARG227
    ...
`occupancy%` = 100 * (frames the pair has any heavy-atom pair < CUTOFF) / nframes,
counted at most once per frame, so it is a true 0-100 % per-frame fraction.

Run:  python plot_contacts.py
"""
import re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- parameters
INFILE   = "contact_pairs.dat"
HEATPNG  = "contact_heatmap.png"
BARPNG   = "contact_pairs_top.png"
OUTCSV   = "contact_frequency_matrix.csv"

TOPN     = 20        # number of contacts in the bar chart
MIN_OCC  = 0.0       # heatmap: keep pairs with occupancy% >= this (raise to
                     # zoom onto the interface, e.g. 20)
CMAP     = "viridis" # heatmap colormap
BARCOLOR = "#C44E52"
CUTOFF   = 4.0       # heavy-atom cutoff (A) -- for figure titles only

# ---------------------------------------------------------------- parse
RES = re.compile(r"^[A-Z]{3}\d+$")            # e.g. TYR159 (excludes CLDN/TOXI tags)
resnum = lambda r: int(re.search(r"(\d+)", r).group(1))

recs = []
with open(INFILE) as fh:
    for ln in fh:
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.rstrip("\n").split("\t")
        recs.append((float(f[0]), int(f[2]), f[3], f[4]))   # occ, nframes, cldn, cpe

df = pd.DataFrame(recs, columns=["occ", "nframes", "claudin", "cpe"])
df = df[df.claudin.str.match(RES) & df.cpe.str.match(RES)]   # residue-residue only
nframes = int(df.nframes.iloc[0])
print(f"{len(df)} residue-residue pairs | {nframes:,} frames | "
      f"occ range {df.occ.min():.2f}-{df.occ.max():.2f}%")

# ================================================================ FIGURE 1: heatmap
dfh = df[df.occ >= MIN_OCC]
cord = sorted(dfh.claudin.unique(), key=resnum)   # rows: claudin, by residue number
tord = sorted(dfh.cpe.unique(),     key=resnum)   # cols: CPE,     by residue number
M = (dfh.pivot_table(index="claudin", columns="cpe", values="occ", aggfunc="max")
        .reindex(index=cord, columns=tord))
M.to_csv(OUTCSV)

cmap = plt.get_cmap(CMAP).copy()
cmap.set_bad("#e8e8e8")                           # absent pair (no contact) = grey

fig, ax = plt.subplots(figsize=(max(9, len(tord) * 0.34),
                                max(6, len(cord) * 0.34)))
im = ax.imshow(M.values, aspect="equal", cmap=cmap, vmin=0, vmax=100,
               interpolation="nearest")

ax.set_xticks(range(len(tord))); ax.set_xticklabels(tord, rotation=90, fontsize=7)
ax.set_yticks(range(len(cord))); ax.set_yticklabels(cord, fontsize=7)
ax.set_xticks(np.arange(-.5, len(tord), 1), minor=True)
ax.set_yticks(np.arange(-.5, len(cord), 1), minor=True)
ax.grid(which="minor", color="white", linewidth=0.6)
ax.tick_params(which="minor", length=0)
ax.set_xlabel("CPE residue", fontsize=10)
ax.set_ylabel("Claudin-19 residue", fontsize=10)
ax.set_title(f"Claudin-19 \u2013 CPE residue contact occupancy\n"
             f"(heavy-atom pair < {CUTOFF} \u00c5; {nframes:,} frames)", fontsize=11)

# annotate each filled cell with its occupancy %
for i in range(len(cord)):
    for j in range(len(tord)):
        v = M.values[i, j]
        if np.isnan(v):
            continue
        ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=5,
                color="white" if v < 55 else "black")

cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
cb.set_label("Contact occupancy (% of frames in contact)", fontsize=10)
cb.set_ticks([0, 20, 40, 60, 80, 100])
fig.tight_layout()
fig.savefig(HEATPNG, dpi=300, bbox_inches="tight")
print(f"wrote {HEATPNG}  ({M.shape[0]} claudin x {M.shape[1]} CPE)")

# ================================================================ FIGURE 2: top-N bars
d = df.sort_values("occ", ascending=False).head(TOPN)
labels = [f"{c}\u2013{t}" for c, t in zip(d.claudin, d.cpe)]
vals   = d.occ.values
y      = np.arange(len(d))[::-1]                  # highest occupancy at top

fig2, ax2 = plt.subplots(figsize=(7, 0.42 * len(d) + 1))
ax2.barh(y, vals, color=BARCOLOR, height=0.8)
ax2.set_yticks(y); ax2.set_yticklabels(labels)
ax2.set_xlim(0, 100)
ax2.set_xlabel("Contact occupancy (% of frames in contact)")
ax2.set_title(f"Top {TOPN} Claudin-19 \u2013 CPE interface contacts\n"
              f"(heavy-atom pair < {CUTOFF} \u00c5)", fontsize=11)
for yi, v in zip(y, vals):
    ax2.text(v + 1, yi, f"{v:.0f}", va="center", ha="left", fontsize=8)
ax2.margins(y=0.01)
ax2.spines[["top", "right"]].set_visible(False)
fig2.tight_layout()
fig2.savefig(BARPNG, dpi=300, bbox_inches="tight")
print(f"wrote {BARPNG}  (top {TOPN}: {labels[0]} {vals[0]:.1f}% ... {labels[-1]} {vals[-1]:.1f}%)")
