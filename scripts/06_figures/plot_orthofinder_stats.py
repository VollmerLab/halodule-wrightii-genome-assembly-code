#!/usr/bin/env python3
"""
OrthoFinder per-species statistics figure.

Input:  results/orthology/orthofinder/results/Results_*/Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv
Output: figures/fig_orthofinder_stats.png/.pdf
"""
import os
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

STATS_F  = os.path.join(glob.glob("results/orthology/orthofinder/results/Results_*/")[0],
    "Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv")
OUT_DIR  = "figures"
os.makedirs(OUT_DIR, exist_ok=True)

# ── Parse statistics table ─────────────────────────────────────────────────────
with open(STATS_F) as f:
    header = f.readline().strip().split('\t')
    rows = {}
    for line in f:
        line = line.rstrip('\n')
        if not line or '\t' not in line: break
        parts = line.split('\t')
        rows[parts[0]] = parts[1:]

species_order = [
    "Halodule_wrightii", "Cymodocea_nodosa",
    "Posidonia_oceanica", "Thalassia_testudinum", "Zostera_marina"
]
LABELS = {
    "Halodule_wrightii":   r"$\it{H.\ wrightii}$",
    "Cymodocea_nodosa":    r"$\it{C.\ nodosa}$",
    "Posidonia_oceanica":  r"$\it{P.\ oceanica}$",
    "Thalassia_testudinum":r"$\it{T.\ testudinum}$",
    "Zostera_marina":      r"$\it{Z.\ marina}$",
}
COLORS = {
    "Halodule_wrightii":   "#1f77b4",
    "Cymodocea_nodosa":    "#7fbfef",
    "Posidonia_oceanica":  "#aec7e8",
    "Thalassia_testudinum":"#d62728",
    "Zostera_marina":      "#9467bd",
}

sp_idx = {sp: i for i, sp in enumerate(header)}

def get_val(row_name, sp, dtype=float):
    i = sp_idx.get(sp)
    if i is None: return 0
    try: return dtype(rows[row_name][i])
    except: return 0

n_genes   = [get_val("Number of genes", sp, int) for sp in species_order]
pct_in_og = [get_val("Percentage of genes in orthogroups", sp) for sp in species_order]
n_sp_ogs  = [get_val("Number of species-specific orthogroups", sp, int) for sp in species_order]
n_genes_sp = [get_val("Number of genes in species-specific orthogroups", sp, int) for sp in species_order]

labels = [LABELS[sp] for sp in species_order]
colors = [COLORS[sp] for sp in species_order]
x = np.arange(len(species_order))

# ── Figure ─────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(14, 10))
gs  = gridspec.GridSpec(2, 2, figure=fig, hspace=0.45, wspace=0.35)

# Panel A: total gene count
ax1 = fig.add_subplot(gs[0, 0])
bars = ax1.bar(x, n_genes, color=colors, edgecolor='white', linewidth=0.5)
ax1.set_xticks(x); ax1.set_xticklabels(labels, rotation=30, ha='right', fontsize=9)
ax1.set_ylabel('Number of annotated genes', fontsize=10)
ax1.set_title('a)   Gene count per species', loc='left', fontweight='bold', fontsize=11)
ax1.tick_params(labelsize=9)
for bar, v in zip(bars, n_genes):
    ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1500,
             f'{v:,}', ha='center', va='bottom', fontsize=7, rotation=90)
ax1.set_ylim(0, max(n_genes) * 1.25)
ax1.spines[['top', 'right']].set_visible(False)

# Panel B: % genes in orthogroups
ax2 = fig.add_subplot(gs[0, 1])
bars2 = ax2.bar(x, pct_in_og, color=colors, edgecolor='white', linewidth=0.5)
ax2.set_xticks(x); ax2.set_xticklabels(labels, rotation=30, ha='right', fontsize=9)
ax2.set_ylabel('Genes in orthogroups (%)', fontsize=10)
ax2.set_title('b)   Orthogroup membership', loc='left', fontweight='bold', fontsize=11)
ax2.set_ylim(0, 105); ax2.axhline(100, color='#ccc', lw=0.5, ls='--')
ax2.tick_params(labelsize=9)
for bar, v in zip(bars2, pct_in_og):
    ax2.text(bar.get_x() + bar.get_width()/2, v + 0.5,
             f'{v:.1f}%', ha='center', va='bottom', fontsize=8.5)
ax2.spines[['top', 'right']].set_visible(False)

# Panel C: species-specific orthogroups
ax3 = fig.add_subplot(gs[1, 0])
bars3 = ax3.bar(x, n_sp_ogs, color=colors, edgecolor='white', linewidth=0.5)
ax3.set_xticks(x); ax3.set_xticklabels(labels, rotation=30, ha='right', fontsize=9)
ax3.set_ylabel('Species-specific orthogroups', fontsize=10)
ax3.set_title('c)   Species-specific orthogroups', loc='left', fontweight='bold', fontsize=11)
ax3.tick_params(labelsize=9)
for bar, v in zip(bars3, n_sp_ogs):
    ax3.text(bar.get_x() + bar.get_width()/2, v + 30,
             f'{v:,}', ha='center', va='bottom', fontsize=8)
ax3.spines[['top', 'right']].set_visible(False)

# Panel D: % genes in species-specific OGs
pct_sp = [n_genes_sp[i]/n_genes[i]*100 if n_genes[i] else 0 for i in range(len(species_order))]
ax4 = fig.add_subplot(gs[1, 1])
bars4 = ax4.bar(x, pct_sp, color=colors, edgecolor='white', linewidth=0.5)
ax4.set_xticks(x); ax4.set_xticklabels(labels, rotation=30, ha='right', fontsize=9)
ax4.set_ylabel('Genes in species-specific OGs (%)', fontsize=10)
ax4.set_title('d)   Species-specific gene fraction', loc='left', fontweight='bold', fontsize=11)
ax4.tick_params(labelsize=9)
for bar, v in zip(bars4, pct_sp):
    ax4.text(bar.get_x() + bar.get_width()/2, v + 0.3,
             f'{v:.1f}%', ha='center', va='bottom', fontsize=8.5)
ax4.spines[['top', 'right']].set_visible(False)


out = os.path.join(OUT_DIR, "fig_orthofinder_stats.png")
fig.savefig(out, dpi=300, bbox_inches='tight')
fig.savefig(out.replace('.png', '.pdf'), bbox_inches='tight')
print(f"Saved: {out}")
