#!/usr/bin/env python3
"""
Annotation summary for H. wrightii (cleaned annotation): feature counts and
gene, exon and intron length distributions.

Input:  results/contamination/annotation/seagrass_seagrass.Genome.V1.gff3
Output: results/figures/fig_annotation_stats.png/.pdf
"""
import os, sys, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

GFF3    = "results/contamination/annotation/seagrass_seagrass.Genome.V1.gff3"
OUT_DIR = "results/figures"
os.makedirs(OUT_DIR, exist_ok=True)

print("Parsing GFF3...", flush=True)

gene_lengths   = []
mrna_lengths   = []
exon_lengths   = []
exons_per_mrna = collections.defaultdict(list)  # mrna_id → [exon_lens]
cds_lengths    = []

# Track exon and CDS coords grouped by mRNA parent
mrna_exons = collections.defaultdict(list)
mrna_cds   = collections.defaultdict(list)
gene_coords = {}  # gene_id → (start, end)

def parse_attr(attr_str, key):
    for token in attr_str.split(";"):
        token = token.strip()
        if token.startswith(key + "="):
            return token[len(key)+1:]
    return None

with open(GFF3) as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        feat = p[2]
        try:
            start, end = int(p[3]), int(p[4])
        except ValueError:
            continue
        length = end - start + 1
        attr = p[8]

        if feat == "gene":
            gid = parse_attr(attr, "ID")
            if gid:
                gene_coords[gid] = (start, end)
                gene_lengths.append(length)

        elif feat in ("mRNA", "transcript"):
            mrna_lengths.append(length)

        elif feat == "exon":
            parent = parse_attr(attr, "Parent")
            if parent:
                mrna_exons[parent].append(length)
            exon_lengths.append(length)

        elif feat == "CDS":
            parent = parse_attr(attr, "Parent")
            if parent:
                mrna_cds[parent].append(length)

print(f"  {len(gene_lengths):,} genes, {len(mrna_lengths):,} mRNAs, {len(exon_lengths):,} exons", flush=True)

# Compute intron lengths: for each mRNA with ≥2 exons, sort exons by position
# Reparse for intron computation using sorted exon coords
print("Computing introns...", flush=True)
mrna_exon_coords = collections.defaultdict(list)  # mrna_id → [(start, end)]
with open(GFF3) as f:
    for line in f:
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        if p[2] != "exon": continue
        try: start, end = int(p[3]), int(p[4])
        except ValueError: continue
        parent = parse_attr(p[8], "Parent")
        if parent:
            mrna_exon_coords[parent].append((start, end))

intron_lengths = []
exons_per_gene_list = []
for mrna_id, coords in mrna_exon_coords.items():
    coords.sort()
    n_exons = len(coords)
    exons_per_gene_list.append(n_exons)
    for i in range(len(coords) - 1):
        intron_len = coords[i+1][0] - coords[i][1] - 1
        if intron_len > 0:
            intron_lengths.append(intron_len)

print(f"  {len(intron_lengths):,} introns computed, median {np.median(intron_lengths):.0f} bp", flush=True)

# ── Summary stats ──────────────────────────────────────────────────────────────
n_genes      = len(gene_lengths)
n_mrnas      = len(mrna_lengths)
n_exons      = len(exon_lengths)
n_introns    = len(intron_lengths)
med_gene     = np.median(gene_lengths)
med_exon     = np.median(exon_lengths)
med_intron   = np.median(intron_lengths)
med_exons_pg = np.median(exons_per_gene_list)

print(f"\nSummary:")
print(f"  Genes:           {n_genes:,}  (median {med_gene/1000:.1f} kb)")
print(f"  mRNAs:           {n_mrnas:,}")
print(f"  Exons:           {n_exons:,}  (median {med_exon:.0f} bp)")
print(f"  Introns:         {n_introns:,} (median {med_intron:.0f} bp)")
print(f"  Exons/transcript:{med_exons_pg:.1f} (median)")

# ── Plot ───────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(14, 10))
gs  = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.38)

BLUE   = "#2166ac"
GREEN  = "#4dac26"
RED    = "#d73027"
ORANGE = "#f4a582"

# Panel A — feature counts
ax_a = fig.add_subplot(gs[0, 0])
labels   = ["Genes", "mRNAs", "Exons", "Introns"]
counts   = [n_genes, n_mrnas, n_exons, n_introns]
colors_a = [BLUE, GREEN, RED, ORANGE]
bars = ax_a.bar(labels, counts, color=colors_a, edgecolor="white", linewidth=0.5)
for bar, cnt in zip(bars, counts):
    ax_a.text(bar.get_x() + bar.get_width()/2, bar.get_height() + max(counts)*0.01,
              f"{cnt:,}", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
ax_a.set_ylabel("Count", fontsize=11)
ax_a.set_title("a)   Feature counts", loc="left", fontsize=11, fontweight="bold")
ax_a.yaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
ax_a.set_ylim(0, max(counts) * 1.18)
ax_a.spines[["top","right"]].set_visible(False)

# Panel B — gene length distribution
ax_b = fig.add_subplot(gs[0, 1])
gl_kb = np.array(gene_lengths) / 1000
bins_b = np.logspace(np.log10(max(gl_kb.min(), 0.1)), np.log10(gl_kb.max()), 50)
ax_b.hist(gl_kb, bins=bins_b, color=BLUE, edgecolor="white", linewidth=0.3)
ax_b.axvline(med_gene/1000, color="#b2182b", lw=1.5, linestyle="--",
             label=f"Median {med_gene/1000:.1f} kb")
ax_b.set_xscale("log")
ax_b.set_xlabel("Gene length (kb)", fontsize=11)
ax_b.set_ylabel("Count", fontsize=11)
ax_b.set_title("b)   Gene length", loc="left", fontsize=11, fontweight="bold")
ax_b.legend(fontsize=9, frameon=False)
ax_b.spines[["top","right"]].set_visible(False)

# Panel C — exon length distribution
ax_c = fig.add_subplot(gs[1, 0])
el   = np.array(exon_lengths)
bins_c = np.logspace(np.log10(max(el.min(), 1)), np.log10(el.max()), 50)
ax_c.hist(el, bins=bins_c, color=RED, edgecolor="white", linewidth=0.3)
ax_c.axvline(med_exon, color="#b2182b", lw=1.5, linestyle="--",
             label=f"Median {med_exon:.0f} bp")
ax_c.set_xscale("log")
ax_c.set_xlabel("Exon length (bp)", fontsize=11)
ax_c.set_ylabel("Count", fontsize=11)
ax_c.set_title("c)   Exon length", loc="left", fontsize=11, fontweight="bold")
ax_c.legend(fontsize=9, frameon=False)
ax_c.spines[["top","right"]].set_visible(False)

# Panel D — intron length distribution
ax_d = fig.add_subplot(gs[1, 1])
il   = np.array(intron_lengths)
bins_d = np.logspace(np.log10(max(il.min(), 1)), np.log10(il.max()), 50)
ax_d.hist(il, bins=bins_d, color=ORANGE, edgecolor="white", linewidth=0.3)
ax_d.axvline(med_intron, color="#b2182b", lw=1.5, linestyle="--",
             label=f"Median {med_intron:.0f} bp")
ax_d.set_xscale("log")
ax_d.set_xlabel("Intron length (bp)", fontsize=11)
ax_d.set_ylabel("Count", fontsize=11)
ax_d.set_title("d)   Intron length", loc="left", fontsize=11, fontweight="bold")
ax_d.legend(fontsize=9, frameon=False)
ax_d.spines[["top","right"]].set_visible(False)



out_png = os.path.join(OUT_DIR, "fig_annotation_stats.png")
out_pdf = os.path.join(OUT_DIR, "fig_annotation_stats.pdf")
fig.savefig(out_png, dpi=300, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print(f"\nSaved: {out_png}", flush=True)

