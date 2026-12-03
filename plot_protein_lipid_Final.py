#!/usr/bin/env python
"""
Protein <-> lipid (POPC) contact-occupancy figures for the
Claudin-19 . C-CPE complex.

Input : protein_lipid.dat   (produced by protein_lipid.tcl)
        columns:  occupancy%  count  nframes  segname  residue
        The TRUE protein-lipid rows are those whose 4th column is a
        segment tag (CLDN / TOXI) and whose 5th column is the protein
        residue (e.g. TRP169). Any residue-residue rows in the file are
        protein-protein contacts and are ignored here.

Outputs:
        protein_lipid_heatmap.png     per-residue occupancy strips
        protein_lipid_top.png         top-N longest-lasting contacts (bars)
        protein_lipid_occupancy.csv   the parsed table

Run:    python plot_protein_lipid.py
"""
import re
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.gridspec import GridSpec

# ------------------- knobs -------------------
INFILE   = "protein_lipid.dat"
LIPID    = "POPC"                 # partner lipid (title text only)
CUTOFF   = 4.0                    # contact cutoff in Angstrom (title text only)
TOPN     = 20                     # bars in the top-contacts chart
SEG_TAGS = {"CLDN": "Claudin-19", "TOXI": "C-CPE toxin"}
RANGES   = {"CLDN": (4, 185), "TOXI": (203, 319)}   # full built-in residue ranges
CMAP     = "inferno"
BARCOLOR = "#2E6DA4"
# ---------------------------------------------

mpl.rcParams.update({
    "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 8,
    "figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif",
})

# ------------- parse the .dat -------------
rows = []
with open(INFILE) as fh:
    for line in fh:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        p = line.split("\t") if "\t" in line else line.split()
        if len(p) < 5:
            continue
        occ, count, nframes, c4, c5 = float(p[0]), int(p[1]), int(p[2]), p[3], p[4]
        # keep only true protein-lipid rows: c4 is a segment tag, c5 is AAA###
        if c4 in SEG_TAGS and re.match(r"^[A-Z]{3}\d+$", c5):
            m = re.match(r"^([A-Z]{3})(\d+)$", c5)
            rows.append(dict(segment=c4, resname=m.group(1), resid=int(m.group(2)),
                             occupancy_pct=occ, frames_in_contact=count, nframes=nframes))

if not rows:
    raise SystemExit(f"No protein-lipid rows found in {INFILE}. "
                     "Expected rows like '99.95  19004  19013  CLDN  TRP169'.")

rows.sort(key=lambda r: r["occupancy_pct"], reverse=True)
NFRAMES = rows[0]["nframes"]

# write the CSV
with open("protein_lipid_occupancy.csv", "w") as fo:
    fo.write("segment,resname,resid,occupancy_pct,frames_in_contact,nframes\n")
    for r in rows:
        fo.write(f"{r['segment']},{r['resname']},{r['resid']},"
                 f"{r['occupancy_pct']:.2f},{r['frames_in_contact']},{r['nframes']}\n")

# occupancy lookup per segment
occ = {seg: {} for seg in SEG_TAGS}
resn = {seg: {} for seg in SEG_TAGS}
for r in rows:
    occ[r["segment"]][r["resid"]] = r["occupancy_pct"]
    resn[r["segment"]][r["resid"]] = r["resname"]

# =================== FIGURE 1: heatmap strips ===================
prof = {}
for seg, (lo, hi) in RANGES.items():
    prof[seg] = [occ[seg].get(i, 0.0) for i in range(lo, hi + 1)]

fig = plt.figure(figsize=(12, 4.8))
gs = GridSpec(2, 1, height_ratios=[1, 1], hspace=0.9,
              left=0.07, right=0.9, top=0.82, bottom=0.14)
cmap = plt.get_cmap(CMAP)

def place_labels(ax, seg, n=8, min_sep=6):
    """label the top-n contacting residues, greedily skipping close ones, staggered."""
    cand = [r for r in rows if r["segment"] == seg]  # already sorted desc
    placed = []
    for r in cand:
        if len(placed) >= n:
            break
        if any(abs(r["resid"] - q) < min_sep for q in placed):
            continue
        placed.append(r["resid"])
    for j, rid in enumerate(sorted(placed)):
        tier = 1.7 if j % 2 == 0 else 2.7
        ax.annotate(f"{resn[seg][rid]}{rid}", xy=(rid, 1), xytext=(rid, tier),
                    ha="center", va="bottom", fontsize=7, rotation=90, color="0.1",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color="0.55"))

im = None
for i, seg in enumerate(["CLDN", "TOXI"]):
    ax = fig.add_subplot(gs[i]); lo, hi = RANGES[seg]
    im = ax.imshow([prof[seg]], aspect="auto", cmap=cmap, vmin=0, vmax=100,
                   extent=[lo - 0.5, hi + 0.5, 0, 1])
    ax.set_yticks([]); ax.set_ylim(0, 3.6); ax.set_xlim(lo - 0.5, hi + 0.5)
    ax.set_ylabel(SEG_TAGS[seg], rotation=0, ha="right", va="center", fontsize=10)
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)
    place_labels(ax, seg)
    ax.set_xlabel("Residue number" if i == 1 else "")

cax = fig.add_axes([0.915, 0.14, 0.018, 0.68])
cb = fig.colorbar(im, cax=cax); cb.set_ticks([0, 20, 40, 60, 80, 100])
cb.set_label(f"Contact occupancy\n(% of frames in contact with {LIPID})", fontsize=9)
fig.suptitle(f"Protein\u2013lipid ({LIPID}) contact occupancy per residue\n"
             f"heavy-atom pair < {CUTOFF} \u00c5 \u00b7 brightest = longest-lasting membrane contact",
             fontsize=12, y=0.99)
fig.savefig("protein_lipid_heatmap.png", bbox_inches="tight")
plt.close(fig)

# =================== FIGURE 2: top-N bar chart ===================
top = rows[:TOPN]
labels = [f"{r['segment'][0]}:{r['resname']}{r['resid']}" for r in top]  # C:/T: prefix
vals = [r["occupancy_pct"] for r in top]

figh = max(4.5, 0.32 * TOPN + 1.2)
fig2, ax2 = plt.subplots(figsize=(8, figh))
ypos = range(len(top))
ax2.barh(list(ypos), vals, color=BARCOLOR, edgecolor="white", height=0.78)
ax2.set_yticks(list(ypos))
ax2.set_yticklabels(labels, fontsize=8)
ax2.invert_yaxis()                      # highest at top
ax2.set_xlim(0, 100)
ax2.set_xlabel(f"Contact occupancy (% of frames in contact with {LIPID})")
ax2.set_title(f"Top {TOPN} longest-lasting protein\u2013{LIPID} contacts\n"
              f"heavy-atom pair < {CUTOFF} \u00c5 \u00b7 {NFRAMES:,} frames", fontsize=11)
for sp in ["top", "right"]:
    ax2.spines[sp].set_visible(False)
for y, v in zip(ypos, vals):
    ax2.text(v + 1, y, f"{v:.1f}", va="center", ha="left", fontsize=7.5, color="0.2")
fig2.tight_layout()
fig2.savefig("protein_lipid_top.png", bbox_inches="tight")
plt.close(fig2)

print(f"parsed {len(rows)} protein\u2013{LIPID} residue rows | {NFRAMES:,} frames")
print("wrote protein_lipid_heatmap.png, protein_lipid_top.png, protein_lipid_occupancy.csv")
print(f"top contact: {labels[0]} {vals[0]:.1f}%  |  #{TOPN}: {labels[-1]} {vals[-1]:.1f}%")
