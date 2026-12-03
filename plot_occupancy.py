#!/usr/bin/env python3
"""Rank and plot contact occupancy from contact_pairs.dat / protein_lipid.dat."""
import numpy as np
import matplotlib.pyplot as plt

TOPN = 20   # how many top contacts to show

# ---------- Step 1: residue-residue interface contacts ----------
pct, cres, tres = [], [], []
with open("contact_pairs.dat") as fh:
    for ln in fh:
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.rstrip("\n").split("\t")
        pct.append(float(f[0])); cres.append(f[3]); tres.append(f[4])
pct = np.array(pct)
labels = [f"{c}\u2013{t}" for c, t in zip(cres, tres)]   # CLDN_res–TOXI_res

order = np.argsort(pct)[::-1][:TOPN]
fig, ax = plt.subplots(figsize=(7, 0.35*len(order)+1))
ax.barh([labels[i] for i in order][::-1], pct[order][::-1], color="#C44E52")
ax.set_xlabel("Contact occupancy (% of frames)")
ax.set_title(f"Top {TOPN} CLDN\u2013CPE interface contacts")
ax.margins(y=0.01)
fig.tight_layout(); fig.savefig("contact_pairs_top.png", dpi=300)
print("wrote contact_pairs_top.png")
print("\nTop 10 longest-lasting interface contacts:")
for i in order[:10]:
    print(f"  {labels[i]:20s} {pct[i]:6.1f}%")

# ---------- Step 2: protein-lipid contacts ----------
try:
    lpct, seg, res = [], [], []
    with open("protein_lipid.dat") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            lpct.append(float(f[0])); seg.append(f[3]); res.append(f[4])
    lpct = np.array(lpct)
    llab = [f"{s}:{r}" for s, r in zip(seg, res)]
    o2 = np.argsort(lpct)[::-1][:TOPN]
    fig2, ax2 = plt.subplots(figsize=(7, 0.35*len(o2)+1))
    ax2.barh([llab[i] for i in o2][::-1], lpct[o2][::-1], color="#55A868")
    ax2.set_xlabel("Lipid-contact occupancy (% of frames)")
    ax2.set_title(f"Top {TOPN} protein\u2013POPC contacts")
    fig2.tight_layout(); fig2.savefig("protein_lipid_top.png", dpi=300)
    print("wrote protein_lipid_top.png")
except FileNotFoundError:
    print("protein_lipid.dat not found - run protein_lipid.tcl first")
