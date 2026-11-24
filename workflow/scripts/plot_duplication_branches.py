#!/usr/bin/env python3
"""
Gene-duplication events (OrthoFinder gene-tree reconciliation, support >= 0.5)
per species-tree branch. On (Thalassia,(Zostera,(Posidonia,(Cymodocea,Halodule)N3)N2)N1)N0,
duplications on the H. wrightii terminal branch postdate the split from C. nodosa,
and those at N3 are shared with C. nodosa.

Input:  results/orthology/orthofinder/results/Results_final/Gene_Duplication_Events/Duplications.tsv
Output: results/figures/fig_duplication_branches.png/.pdf
"""
import sys, csv, os
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

dup_file = "results/orthology/orthofinder/results/Results_final/Gene_Duplication_Events/Duplications.tsv"
out_fig = "results/figures/fig_duplication_branches.png"
os.makedirs("results/figures", exist_ok=True)

SUPPORT_MIN = 0.5
counts = Counter()
with open(dup_file) as f:
    r = csv.reader(f, delimiter="\t")
    next(r)
    for row in r:
        node, support = row[1], float(row[3])
        if support >= SUPPORT_MIN:
            counts[node] += 1

# species-tree branch order (leaves + internal), with readable labels
ORDER = [
    ("Halodule_wrightii", r"$\it{H.\ wrightii}$ (terminal)"),
    ("N3", "Cymodoceaceae MRCA ⟨N3⟩\n(shared " r"$\it{H.\ wrightii}$" " + " r"$\it{C.\ nodosa}$)"),
    ("Cymodocea_nodosa", r"$\it{C.\ nodosa}$ (terminal)"),
    ("Posidonia_oceanica", r"$\it{P.\ oceanica}$ (terminal)"),
    ("Thalassia_testudinum", r"$\it{T.\ testudinum}$ (terminal)"),
    ("Zostera_marina", r"$\it{Z.\ marina}$ (terminal)"),
    ("N2", "⟨N2⟩ post-" r"$\it{Posidonia}$"),
    ("N1", "⟨N1⟩ post-" r"$\it{Zostera}$"),
    ("N0", "⟨N0⟩ root"),
]
hw = counts["Halodule_wrightii"]
n3 = counts["N3"]
pct = 100 * hw / (hw + n3)
print(f"Duplications (support >= {SUPPORT_MIN}) per species-tree node:")
for node, lab in ORDER:
    print(f"  {node:22s} {counts[node]:6d}")
print(f"\nH. wrightii lineage-specificity: terminal {hw} vs shared-Cymodoceaceae (N3) {n3}")
print(f"  => {pct:.1f}% of H. wrightii-involving placeable duplications are lineage-specific "
      f"(post-C. nodosa split); ratio {hw/max(n3,1):.0f}:1")

labels = [lab for _, lab in ORDER]
vals = [counts[node] for node, _ in ORDER]
colors = ["#E63946"] + ["#457B9D"] + ["#8aa0b8"] * (len(ORDER) - 2)
fig, ax = plt.subplots(figsize=(9, 5.5))
y = range(len(labels))
ax.barh(list(y), vals, color=colors, edgecolor="white")
ax.set_yticks(list(y)); ax.set_yticklabels(labels, fontsize=9); ax.invert_yaxis()
ax.set_xlabel("High-confidence gene duplications (OrthoFinder, support ≥ 0.5)")
for yi, v in zip(y, vals):
    ax.text(v + max(vals) * 0.01, yi, f"{v:,}", va="center", fontsize=8)
fig.tight_layout()
fig.savefig(out_fig, dpi=300, bbox_inches="tight")
fig.savefig(out_fig.replace(".png", ".pdf"), bbox_inches="tight")
print(f"\nWrote {out_fig}")
