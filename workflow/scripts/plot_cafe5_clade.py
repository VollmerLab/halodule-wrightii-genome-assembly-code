#!/usr/bin/env python3
"""
Per-branch CAFE5 net expansion/contraction bar chart.

Input:  results/orthology/cafe5/Base_clade_results.txt
Output: results/figures/fig_cafe5_clade_net.png/.pdf
"""
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT_DIR = "results/figures"
os.makedirs(OUT_DIR, exist_ok=True)
CLADE_FILE = "results/orthology/cafe5/Base_clade_results.txt"

# Maps CAFE5's raw Taxon_ID column to a readable branch label, in tree order:
# (Thalassia,(Zostera,(Posidonia,(Cymodocea,Halodule)<9>)<8>)<7>)<6>
LABELS = {
    "Thalassia_testudinum<1>": r"$\it{Thalassia\ testudinum}$",
    "<7>": "anc. post-" r"$\it{Thalassia}$" " (⟨7⟩)",
    "Zostera_marina<2>": r"$\it{Zostera\ marina}$",
    "<8>": "anc. post-" r"$\it{Zostera}$" " (⟨8⟩)",
    "Posidonia_oceanica<3>": r"$\it{Posidonia\ oceanica}$",
    "<9>": "anc. Cymodoceaceae (⟨9⟩)",
    "Cymodocea_nodosa<4>": r"$\it{Cymodocea\ nodosa}$",
    "Halodule_wrightii<5>": r"$\it{Halodule\ wrightii}$",
}
ORDER = list(LABELS.keys())

raw = {}
with open(CLADE_FILE) as f:
    next(f)  # header
    for line in f:
        taxon, inc, dec = line.strip().split("\t")
        raw[taxon] = int(inc) - int(dec)

labels = [LABELS[t] for t in ORDER]
net = [raw[t] for t in ORDER]
colors = ["#E07A5F" if n < 0 else "#3D5A80" for n in net]
colors[ORDER.index("Halodule_wrightii<5>")] = "#E63946"  # highlight the focal species

fig, ax = plt.subplots(figsize=(9, 5.5))
y = np.arange(len(labels))
ax.barh(y, net, color=colors, edgecolor="white")
ax.set_yticks(y)
ax.set_yticklabels(labels)
ax.invert_yaxis()
ax.axvline(0, color="#333", linewidth=0.8)
ax.set_xlabel("Net gene family change (Increase − Decrease)")
hw = raw["Halodule_wrightii<5>"]
for yi, n in zip(y, net):
    ax.text(n + (60 if n >= 0 else -60), yi, f"{n:+,}", va="center",
             ha="left" if n >= 0 else "right", fontsize=9)
ax.set_xlim(min(net) * 1.35, max(net) * 1.18)

fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_cafe5_clade_net.png")
fig.savefig(out, dpi=300, bbox_inches="tight")
fig.savefig(out.replace(".png", ".pdf"), bbox_inches="tight")
print(f"Wrote {out}")
