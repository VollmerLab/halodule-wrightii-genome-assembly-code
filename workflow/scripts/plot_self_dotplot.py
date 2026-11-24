#!/usr/bin/env python3
"""
Self-synteny dot plot of H. wrightii in genomic coordinates (Mb), with anchor
pairs coloured by homeologous superscaffold pair (from plot_circos_self.py).

Inputs:
  - resources/reference/halodule.chromosome.fa.fai
  - results/comparative/jcvi/halo.bed, halo.halo2.anchors
  - results/figures/homeologous_scaffold_pairs.tsv
Output: results/figures/fig_self_dotplot.png/.pdf
"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

JCVI_DIR = "results/comparative/jcvi"
FAI      = "resources/reference/halodule.chromosome.fa.fai"
PAIRS_TSV= "results/figures/homeologous_scaffold_pairs.tsv"
OUT_DIR  = "results/figures"
os.makedirs(OUT_DIR, exist_ok=True)

short = lambda c: c.replace("Superscaffold", "Chr")
long_ = lambda s: s.replace("Chr", "Superscaffold")

# ── 1. Scaffold sizes and cumulative offsets (SS1-20) ────────────────────────
chrs = {}
with open(FAI) as f:
    for line in f:
        p = line.split()
        if p[0].startswith("Superscaffold") and int(p[0].replace("Superscaffold", "")) <= 20:
            chrs[p[0]] = int(p[1])
chrs = dict(sorted(chrs.items(), key=lambda x: int(x[0].replace("Superscaffold", ""))))

offset, run = {}, 0
for name, size in chrs.items():
    offset[name] = run
    run += size
TOTAL = run
print(f"{len(chrs)} scaffolds, {TOTAL/1e9:.2f} Gb", flush=True)

# ── 2. Gene positions → global coordinate ────────────────────────────────────
pos = {}
with open(os.path.join(JCVI_DIR, "halo.bed")) as f:
    for line in f:
        p = line.split()
        if len(p) >= 4 and p[0] in offset:
            pos[p[3]] = (p[0], offset[p[0]] + (int(p[1]) + int(p[2])) // 2)

# ── 3. Homeologous pairs (from the circos script's table) ────────────────────
pair_of, pair_label = {}, {}
with open(PAIRS_TSV) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        i = int(row["pair_id"]) - 1
        a, b = long_(row["scaffold_a"]), long_(row["scaffold_b"])
        pair_of[frozenset((a, b))] = i
        pair_label[i] = f'{row["scaffold_a"]}–{row["scaffold_b"]}'
print(f"{len(pair_of)} homeologous pairs loaded", flush=True)

# ── 4. Anchor pairs → points, classified ─────────────────────────────────────
# Anchors are symmetric (each pair appears in both directions), which is what makes the
# plot symmetric about the diagonal — standard for a self dotplot, so keep both.
diag_x, diag_y = [], []
homeo = {i: ([], []) for i in pair_label}
other_x, other_y = [], []

with open(os.path.join(JCVI_DIR, "halo.halo2.anchors")) as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 2 or p[0] not in pos or p[1] not in pos:
            continue
        (ca, xa), (cb, xb) = pos[p[0]], pos[p[1]]
        if ca == cb:
            diag_x.append(xa); diag_y.append(xb)
        else:
            i = pair_of.get(frozenset((ca, cb)))
            if i is None:
                other_x.append(xa); other_y.append(xb)
            else:
                homeo[i][0].append(xa); homeo[i][1].append(xb)

n_homeo = sum(len(v[0]) for v in homeo.values())
print(f"points: {len(diag_x)} same-scaffold, {n_homeo} homeologous, {len(other_x)} other",
      flush=True)

# ── 5. Draw ──────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(12, 12))
cmap = plt.get_cmap("tab10")

ax.scatter(diag_x, diag_y, s=1.2, c="#bbbbbb", lw=0, rasterized=True,
           label="within-scaffold (incl. self-diagonal)")
if other_x:
    ax.scatter(other_x, other_y, s=1.2, c="#777777", lw=0, rasterized=True,
               label="other between-scaffold")
for i, (xs, ys) in homeo.items():
    ax.scatter(xs, ys, s=2.4, color=cmap(i % 10), lw=0, rasterized=True)

# Scaffold boundaries + centred labels
for name, size in chrs.items():
    o = offset[name]
    ax.axvline(o, color="white", lw=0.8, zorder=3)
    ax.axhline(o, color="white", lw=0.8, zorder=3)
    ax.axvline(o, color="#cccccc", lw=0.4, zorder=2)
    ax.axhline(o, color="#cccccc", lw=0.4, zorder=2)
ticks  = [offset[n] + chrs[n] / 2 for n in chrs]
labels = [short(n) for n in chrs]
ax.set_xticks(ticks); ax.set_xticklabels(labels, rotation=90, fontsize=7.5)
ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=7.5)
ax.set_xlim(0, TOTAL); ax.set_ylim(0, TOTAL)
ax.set_aspect("equal")
ax.set_facecolor("#fafafa")
for s in ax.spines.values():
    s.set_linewidth(0.6)

ax.set_xlabel(r"$\it{Halodule\ wrightii}$  (Chr1–20, 4.83 Gb)", fontsize=11)
ax.set_ylabel(r"$\it{Halodule\ wrightii}$  (same genome)", fontsize=11)

handles = [mpatches.Patch(color=cmap(i % 10), label=pair_label[i])
           for i in sorted(pair_label)]
handles.append(mpatches.Patch(color="#bbbbbb", label="within-scaffold / self-diagonal"))
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0),
          fontsize=8.5, frameon=False, title="Homeologous pairs", title_fontsize=9.5)

png = os.path.join(OUT_DIR, "fig_self_dotplot.png")
pdf = os.path.join(OUT_DIR, "fig_self_dotplot.pdf")
fig.savefig(png, dpi=300, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
print(f"Wrote {png}\nWrote {pdf}", flush=True)
