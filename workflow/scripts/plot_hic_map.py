#!/usr/bin/env python3
"""
Hi-C contact map of H. wrightii (1 Mb bins, log10 contacts).

Input:  results/hic/all.1mb.cool
Output: results/figures/fig_hic_map.png/.pdf
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import cooler

cool_path = "results/hic/all.1mb.cool"
out_png   = "results/figures/fig_hic_map.png"
os.makedirs("results/figures", exist_ok=True)
out_pdf   = out_png.replace(".png", ".pdf")

print(f"Loading {cool_path} ...", flush=True)
c = cooler.Cooler(cool_path)
print(f"  Resolution: {c.binsize:,} bp  |  n_bins: {c.info['nbins']:,}", flush=True)

# Fetch balanced matrix for the top 20 scaffolds only
chroms = c.chromnames
print(f"  Chroms: {chroms[:5]} ... ({len(chroms)} total)", flush=True)

# Full genome matrix (may be large — use low resolution)
print("Fetching genome-wide matrix ...", flush=True)
mat = c.matrix(balance=False)[:]
mat = mat.astype(float)

# Log transform; zero out diagonal for visibility
np.fill_diagonal(mat, 0)
with np.errstate(divide="ignore", invalid="ignore"):
    log_mat = np.where(mat > 0, np.log10(mat + 1), 0)

fig, ax = plt.subplots(1, 1, figsize=(10, 10))
im = ax.imshow(log_mat, cmap="Reds", aspect="equal", interpolation="nearest",
               vmin=0, vmax=np.percentile(log_mat[log_mat > 0], 98) if np.any(log_mat > 0) else 1)
plt.colorbar(im, ax=ax, shrink=0.6, label="log₁₀(contacts + 1)")
ax.set_xlabel(f"Genomic bins ({c.binsize//1000} kb)")
ax.set_ylabel(f"Genomic bins ({c.binsize//1000} kb)")

# Add chromosome boundary lines
chrom_sizes = c.chromsizes
cumulative  = 0
boundaries  = []
for ch in c.chromnames:
    n_bins = int(np.ceil(chrom_sizes[ch] / c.binsize))
    boundaries.append((cumulative, ch))
    cumulative += n_bins
for pos, ch in boundaries:
    ax.axhline(pos, color="grey", lw=0.3, alpha=0.6)
    ax.axvline(pos, color="grey", lw=0.3, alpha=0.6)

# Chromosome labels on boundary ticks (only for major scaffolds)
major = [(pos, ch) for pos, ch in boundaries if ch.startswith("Superscaffold")]
if major:
    tick_pos   = [pos for pos, _ in major]
    tick_label = [ch.replace("Superscaffold", "Chr") for _, ch in major]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_label, rotation=90, fontsize=7)
    ax.set_yticks(tick_pos)
    ax.set_yticklabels(tick_label, fontsize=7)

fig.tight_layout()
fig.savefig(out_png, dpi=300, bbox_inches="tight")
fig.savefig(out_pdf, bbox_inches="tight")
print(f"Saved: {out_png}", flush=True)
