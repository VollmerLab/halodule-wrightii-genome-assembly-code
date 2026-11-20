#!/usr/bin/env python3
"""
Circos plot: H. wrightii chromosome-scale superscaffolds with gene and repeat
density (1 Mb windows) and syntenic links to C. nodosa (JCVI blocks after the
--minspan 30 screen).

Inputs:
  - resources/reference/halodule.chromosome.fa.fai
  - results/comparative/jcvi/halo.bed, cymodocea_nodosa.bed
  - results/comparative/jcvi/halo.cymodocea_nodosa.anchors.simple
  - $HALODULE_DELIVERY/result/annotation_result/01.repeat/all.gff
Output: figures/fig_circos.png/.pdf
"""
import os, sys, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pycirclize import Circos

# ── Paths ─────────────────────────────────────────────────────────────────────
JCVI_DIR   = "results/comparative/jcvi"
FAI        = "resources/reference/halodule.chromosome.fa.fai"
OUT_DIR    = "figures"
REPEAT_GFF = os.path.join(os.environ["HALODULE_DELIVERY"], "result/annotation_result/01.repeat/all.gff")

WINDOW     = 1_000_000   # 1 Mb density windows
os.makedirs(OUT_DIR, exist_ok=True)

# ── 1. H. wrightii chromosome sizes from FAI ──────────────────────────────────
print("Loading chromosome sizes...", flush=True)
halo_chrs = {}
with open(FAI) as f:
    for line in f:
        p = line.split()
        name, size = p[0], int(p[1])
        if name.startswith("Superscaffold"):
            n = int(name.replace("Superscaffold", ""))
            if n <= 20:
                halo_chrs[name] = size
halo_chrs = dict(sorted(halo_chrs.items(),
                         key=lambda x: int(x[0].replace("Superscaffold", ""))))
total_halo = sum(halo_chrs.values())

# ── 2. Gene BED files → position lookup ───────────────────────────────────────
print("Loading BED files...", flush=True)
def load_bed(path):
    d = {}
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) >= 4:
                d[p[3]] = (p[0], int(p[1]), int(p[2]))
    return d

halo_bed = load_bed(os.path.join(JCVI_DIR, "halo.bed"))
cymo_bed = load_bed(os.path.join(JCVI_DIR, "cymodocea_nodosa.bed"))

# C. nodosa chromosome sizes from max gene end position
cymo_chrs = collections.defaultdict(int)
for chrom, start, end in cymo_bed.values():
    cymo_chrs[chrom] = max(cymo_chrs[chrom], end)
cymo_chrs = dict(sorted(cymo_chrs.items()))  # Chr01..Chr18
total_cymo = sum(cymo_chrs.values())

# ── 3. Synteny blocks from .anchors.simple ────────────────────────────────────
print("Loading synteny blocks...", flush=True)
def load_blocks(path, qbed, sbed, qchr_ok, schr_ok):
    blocks = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.split()
            if len(p) < 6: continue
            q1, q2, s1, s2, score = p[0], p[1], p[2], p[3], int(p[4])
            if q1 not in qbed or q2 not in qbed: continue
            if s1 not in sbed or s2 not in sbed: continue
            qc, qs1v, _ = qbed[q1]
            qc2, qs2v, _ = qbed[q2]
            sc, ss1v, _ = sbed[s1]
            sc2, ss2v, _ = sbed[s2]
            if qc != qc2 or qc not in qchr_ok: continue
            if sc not in schr_ok: continue
            blocks.append((qc, min(qs1v, qs2v), max(qs1v, qs2v),
                           sc, min(ss1v, ss2v), max(ss1v, ss2v), score))
    return blocks

hw_set = set(halo_chrs.keys())
cn_set = set(cymo_chrs.keys())

cymo_blocks = load_blocks(
    os.path.join(JCVI_DIR, "halo.cymodocea_nodosa.anchors.simple"),
    halo_bed, cymo_bed, hw_set, cn_set)
print(f"  C. nodosa blocks: {len(cymo_blocks)}", flush=True)

# ── 4. Gene density from halo.bed ─────────────────────────────────────────────
print("Computing gene density...", flush=True)
gene_counts = {name: np.zeros(halo_chrs[name] // WINDOW + 1) for name in halo_chrs}
for chrom, start, end in halo_bed.values():
    if chrom not in halo_chrs: continue
    w = start // WINDOW
    if w < len(gene_counts[chrom]):
        gene_counts[chrom][w] += 1
gene_density = {name: gene_counts[name] / (WINDOW / 1e6) for name in halo_chrs}

# ── 5. Repeat density from all.gff (streaming) ────────────────────────────────
print("Computing repeat density (streaming ~1.6 GB — ~2 min)...", flush=True)
repeat_bp = {name: np.zeros(halo_chrs[name] // WINDOW + 1) for name in halo_chrs}
with open(REPEAT_GFF) as f:
    for i, line in enumerate(f):
        if i % 1_000_000 == 0:
            print(f"  {i//1_000_000}M lines processed...", flush=True)
        if line.startswith("#"): continue
        p = line.split("\t")
        if len(p) < 5: continue
        chrom = p[0]
        if chrom not in halo_chrs: continue
        try:
            start, end = int(p[3]), int(p[4])
        except ValueError:
            continue
        arr = repeat_bp[chrom]
        w0 = start // WINDOW
        w1 = end   // WINDOW
        n_win = len(arr)
        if w0 == w1:
            if w0 < n_win:
                arr[w0] += end - start
        else:
            for w in range(w0, min(w1 + 1, n_win)):
                overlap = min(end, (w+1)*WINDOW) - max(start, w*WINDOW)
                if overlap > 0:
                    arr[w] += overlap

# Normalize repeat fraction to genome-wide [min, max] so relative variation is
# visible. Raw fractions are 0.6-0.85 everywhere (highly repetitive genome) → solid
# bar at 5 Mb; normalization preserves spatial signal at any window size.
_all_rep = np.concatenate([repeat_bp[name] / WINDOW for name in halo_chrs])
_rmin, _rmax = _all_rep.min(), _all_rep.max()
repeat_density = {
    name: (repeat_bp[name] / WINDOW - _rmin) / max(_rmax - _rmin, 1e-6)
    for name in halo_chrs
}

# ── 6. Scale sectors to proportional arcs ────────────────────────────────────
# Target: Hw ~70%, Cn ~30%, gaps ~5%. Keep Hw at real bp; scale Cn.
cn_scale = (total_halo * 0.30) / total_cymo
gap_size = int(total_halo * 0.025)

sectors = {}
for name, size in halo_chrs.items():
    sectors[f"Hw_{name}"] = size
sectors["gap1"] = gap_size
for name, size in cymo_chrs.items():
    sectors[f"Cn_{name}"] = max(1, int(size * cn_scale))
sectors["gap2"] = gap_size

# ── 7. Draw with pycirclize ───────────────────────────────────────────────────
print("Drawing circos...", flush=True)
circos = Circos(sectors, space=0.3)
sector_map = {s.name: s for s in circos.sectors}
sector_names = set(sector_map.keys())

# Color palettes (one shade per chromosome/scaffold)
n_hw = len(halo_chrs)
n_cn = len(cymo_chrs)
hw_colors = [plt.cm.Blues(0.35 + 0.50 * i / max(n_hw-1, 1)) for i in range(n_hw)]
cn_colors = [plt.cm.Greens(0.40 + 0.45 * i / max(n_cn-1, 1)) for i in range(n_cn)]

cn_chr_color = {name: cn_colors[i] for i, name in enumerate(cymo_chrs)}

# H. wrightii chromosome bands + density tracks
for i, (name, size) in enumerate(halo_chrs.items()):
    sname = f"Hw_{name}"
    if sname not in sector_map: continue
    sector = sector_map[sname]
    short  = name.replace("Superscaffold", "Chr")

    # Outer chromosome band
    t_chr = sector.add_track((93, 100))
    t_chr.rect(0, sector.size, fc=hw_colors[i], ec="white", lw=0.2)
    t_chr.text(short, sector.size / 2, color="white", size=5.5,
               fontweight="bold", adjust_rotation=True)

    # Gene density track (inner ring 1)
    dens_g = gene_density[name]
    n_win  = len(dens_g)
    x_pos  = np.array([min(w * WINDOW + WINDOW // 2, size) for w in range(n_win)],
                       dtype=float)
    t_gene = sector.add_track((78, 92), r_pad_ratio=0.05)
    t_gene.fill_between(x_pos, np.zeros(n_win), dens_g,
                         fc="#2166ac", alpha=0.85, lw=0)

    # Repeat density track (inner ring 2)
    dens_r = repeat_density[name]
    t_rep  = sector.add_track((63, 77), r_pad_ratio=0.05)
    t_rep.fill_between(x_pos, np.zeros(n_win), dens_r,
                        fc="#b2182b", alpha=0.75, lw=0)

# C. nodosa chromosome bands
for i, (name, size) in enumerate(cymo_chrs.items()):
    sname = f"Cn_{name}"
    if sname not in sector_map: continue
    sector = sector_map[sname]
    t_chr  = sector.add_track((93, 100))
    t_chr.rect(0, sector.size, fc=cn_colors[i], ec="white", lw=0.2)
    t_chr.text(name, sector.size / 2, color="white", size=5,
               adjust_rotation=True)

# Synteny links: Hw ↔ Cn
for qc, qs, qe, sc, ss, se, score in cymo_blocks:
    hw_sname = f"Hw_{qc}"
    cn_sname = f"Cn_{sc}"
    if hw_sname not in sector_names or cn_sname not in sector_names: continue
    color = cn_chr_color.get(sc, "#2ca02c")
    try:
        circos.link(
            (hw_sname, float(qs), float(qe)),
            (cn_sname, float(ss) * cn_scale, float(se) * cn_scale),
            color=color, alpha=0.35, lw=0,
        )
    except Exception:
        pass

# ── 8. Save ───────────────────────────────────────────────────────────────────
fig = circos.plotfig(figsize=(16, 16))

# Species group labels (arc annotations)
ax = fig.axes[0]

legend_handles = [
    mpatches.Patch(color=plt.cm.Blues(0.6),   label=r"$\it{H.\ wrightii}$ (Chr1–20)"),
    mpatches.Patch(color=plt.cm.Greens(0.6),  label=r"$\it{C.\ nodosa}$ (Chr01–18)"),
    mpatches.Patch(color="#2166ac", label="Gene density (blue track, genes/Mb)"),
    mpatches.Patch(color="#b2182b", label="Repeat density (red track, relative)"),
]
fig.legend(handles=legend_handles, loc="lower center", ncol=2,
           fontsize=9, frameon=False, bbox_to_anchor=(0.5, -0.05))

out_png = os.path.join(OUT_DIR, "fig_circos.png")
out_pdf = os.path.join(OUT_DIR, "fig_circos.pdf")
fig.savefig(out_png, dpi=300, bbox_inches="tight")
fig.savefig(out_pdf,           bbox_inches="tight")
print(f"Saved: {out_png}", flush=True)
