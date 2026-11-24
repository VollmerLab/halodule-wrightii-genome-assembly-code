#!/usr/bin/env python3
"""
Circos plot of H. wrightii self-synteny: links between homeologous blocks on the
20 chromosome-scale superscaffolds, with gene and repeat density (1 Mb windows).

Links are built from the ###-delimited blocks in halo.halo2.anchors. Blocks with
fewer than MIN_PAIRS anchor pairs are skipped, and blocks whose query and subject
spans are identical (local/tandem duplicates) are dropped. Self-comparison blocks
appear twice (A-B and B-A) and are drawn once. Each superscaffold's predominant
partner is written to results/figures/homeologous_scaffold_pairs.tsv (used by
plot_self_dotplot.py).

Inputs:
  - resources/reference/halodule.chromosome.fa.fai
  - results/comparative/jcvi/halo.bed, halo.halo2.anchors
  - $HALODULE_ANNOTATION/01.repeat/all.gff (provider repeat annotation)
Output: results/figures/fig_circos_self.png/.pdf, results/figures/homeologous_scaffold_pairs.tsv
"""
import os, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pycirclize import Circos

# ── Paths ─────────────────────────────────────────────────────────────────────
JCVI_DIR   = "results/comparative/jcvi"
FAI        = "resources/reference/halodule.chromosome.fa.fai"
OUT_DIR    = "results/figures"
REPEAT_GFF = os.path.join(os.environ["HALODULE_ANNOTATION"], "01.repeat/all.gff")

WINDOW    = 1_000_000   # 1 Mb density windows
MIN_PAIRS = 10          # min anchor pairs per block to draw a ribbon
os.makedirs(OUT_DIR, exist_ok=True)

# ── 1. Chromosome sizes (SS1-20, the chromosome-scale scaffolds) ──────────────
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
print(f"  {len(halo_chrs)} scaffolds, {sum(halo_chrs.values())/1e9:.2f} Gb", flush=True)

# ── 2. Gene positions ─────────────────────────────────────────────────────────
print("Loading BED...", flush=True)
halo_bed = {}
with open(os.path.join(JCVI_DIR, "halo.bed")) as f:
    for line in f:
        p = line.split()
        if len(p) >= 4:
            halo_bed[p[3]] = (p[0], int(p[1]), int(p[2]))

# ── 3. Homeologous blocks from the self-synteny anchors ──────────────────────
# Anchors format: `###` separates collinear blocks; each line is
# `queryGene<TAB>subjectGene<TAB>score`.
print("Loading intragenomic (homeologous) blocks...", flush=True)

def block_span(genes):
    """Return (scaffold, start, end) if all genes sit on one kept scaffold."""
    chroms = {halo_bed[g][0] for g in genes if g in halo_bed}
    if len(chroms) != 1:
        return None
    chrom = chroms.pop()
    if chrom not in halo_chrs:
        return None
    starts = [halo_bed[g][1] for g in genes if g in halo_bed]
    ends   = [halo_bed[g][2] for g in genes if g in halo_bed]
    if not starts:
        return None
    return (chrom, min(starts), max(ends))

raw_blocks, cur_q, cur_s = [], [], []
def flush_block():
    if not cur_q:
        return
    q = block_span(cur_q)
    s = block_span(cur_s)
    if q and s and len(cur_q) >= MIN_PAIRS:
        raw_blocks.append((q, s, len(cur_q)))

with open(os.path.join(JCVI_DIR, "halo.halo2.anchors")) as f:
    for line in f:
        if line.startswith("###"):
            flush_block()
            cur_q, cur_s = [], []
            continue
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 2:
            continue
        cur_q.append(p[0])
        cur_s.append(p[1])
flush_block()

print(f"  {len(raw_blocks)} blocks on SS1-20 with >={MIN_PAIRS} pairs", flush=True)

# Deduplicate the symmetric mirror blocks: canonical key is the unordered pair of
# the two spans. Drop the self-diagonal (a region linked to itself) if any survive.
seen, blocks = set(), []
for q, s, n in raw_blocks:
    if q == s:
        continue
    key = tuple(sorted([q, s]))
    if key in seen:
        continue
    seen.add(key)
    blocks.append((q, s, n))

n_inter = sum(1 for q, s, _ in blocks if q[0] != s[0])
n_intra = len(blocks) - n_inter
print(f"  {len(blocks)} unique homeologous ribbons "
      f"({n_inter} between scaffolds, {n_intra} within a scaffold)", flush=True)

# --- Homeologous scaffold pairing ------------------------------------------
# Count ribbons per scaffold pair, then assign each scaffold its single best
# partner.
pair_counts = collections.Counter()
for q, s, _ in blocks:
    if q[0] != s[0]:
        pair_counts[tuple(sorted([q[0], s[0]], key=lambda c: int(c.replace("Superscaffold", ""))))] += 1

best_partner = {}
for (a, b), n in pair_counts.items():
    for x, y in ((a, b), (b, a)):
        if x not in best_partner or n > best_partner[x][1]:
            best_partner[x] = (y, n)

# Keep only reciprocal best hits → the confirmed homeologous pairs
homeolog_pairs = sorted(
    {tuple(sorted([x, y], key=lambda c: int(c.replace("Superscaffold", ""))))
     for x, (y, _) in best_partner.items()
     if best_partner.get(y, (None,))[0] == x},
    key=lambda p: int(p[0].replace("Superscaffold", "")),
)
short = lambda c: c.replace("Superscaffold", "Chr")
paired_scaffolds = {c for p in homeolog_pairs for c in p}
unpaired = [short(c) for c in halo_chrs if c not in paired_scaffolds]

print(f"\n  Reciprocal-best homeologous pairs: {len(homeolog_pairs)}", flush=True)
for a, b in homeolog_pairs:
    print(f"    {short(a):>5} - {short(b):<5}  {pair_counts[(a, b)]:>3} blocks", flush=True)
print(f"  Scaffolds with no partner: {unpaired if unpaired else 'none'}", flush=True)

# Write the pairing table
tbl = os.path.join(OUT_DIR, "homeologous_scaffold_pairs.tsv")
os.makedirs(os.path.dirname(tbl), exist_ok=True)
with open(tbl, "w") as fh:
    fh.write("pair_id\tscaffold_a\tscaffold_b\tn_homeologous_blocks\n")
    for i, (a, b) in enumerate(homeolog_pairs, 1):
        fh.write(f"{i}\t{short(a)}\t{short(b)}\t{pair_counts[(a, b)]}\n")
print(f"  Wrote {tbl}", flush=True)

# One colour per homeologous pair so each duplicate pair reads as one colour
pair_of = {}
for i, (a, b) in enumerate(homeolog_pairs):
    pair_of[a] = i
    pair_of[b] = i

# ── 4. Gene density ───────────────────────────────────────────────────────────
print("Computing gene density...", flush=True)
gene_counts = {name: np.zeros(halo_chrs[name] // WINDOW + 1) for name in halo_chrs}
for chrom, start, _end in halo_bed.values():
    if chrom not in halo_chrs:
        continue
    w = start // WINDOW
    if w < len(gene_counts[chrom]):
        gene_counts[chrom][w] += 1
gene_density = {name: gene_counts[name] / (WINDOW / 1e6) for name in halo_chrs}

# ── 5. Repeat density (streaming ~1.6 GB) ─────────────────────────────────────
print("Computing repeat density (streaming ~1.6 GB — ~2 min)...", flush=True)
repeat_bp = {name: np.zeros(halo_chrs[name] // WINDOW + 1) for name in halo_chrs}
with open(REPEAT_GFF) as f:
    for i, line in enumerate(f):
        if i % 5_000_000 == 0 and i:
            print(f"  {i//1_000_000}M lines...", flush=True)
        if line.startswith("#"):
            continue
        p = line.split("\t")
        if len(p) < 5:
            continue
        chrom = p[0]
        if chrom not in halo_chrs:
            continue
        try:
            start, end = int(p[3]), int(p[4])
        except ValueError:
            continue
        arr = repeat_bp[chrom]
        w0, w1, n_win = start // WINDOW, end // WINDOW, len(arr)
        if w0 == w1:
            if w0 < n_win:
                arr[w0] += end - start
        else:
            for w in range(w0, min(w1 + 1, n_win)):
                overlap = min(end, (w + 1) * WINDOW) - max(start, w * WINDOW)
                if overlap > 0:
                    arr[w] += overlap

# Same normalization rationale as plot_circos.py: raw repeat fraction is 0.6-0.85
# genome-wide, so an absolute scale renders as a solid bar. Normalize to the
# genome-wide [min,max] to keep the spatial signal visible.
_all_rep = np.concatenate([repeat_bp[n] / WINDOW for n in halo_chrs])
_rmin, _rmax = _all_rep.min(), _all_rep.max()
repeat_density = {
    n: (repeat_bp[n] / WINDOW - _rmin) / max(_rmax - _rmin, 1e-6) for n in halo_chrs
}

# ── 6. Draw ───────────────────────────────────────────────────────────────────
print("Drawing circos...", flush=True)
circos = Circos({f"Hw_{n}": s for n, s in halo_chrs.items()}, space=1.2)
sector_map = {s.name: s for s in circos.sectors}

n_hw = len(halo_chrs)
hw_colors = [plt.cm.viridis(i / max(n_hw - 1, 1)) for i in range(n_hw)]
chr_color = {n: hw_colors[i] for i, n in enumerate(halo_chrs)}

for i, (name, size) in enumerate(halo_chrs.items()):
    sector = sector_map[f"Hw_{name}"]
    label  = short(name)

    t_chr = sector.add_track((93, 100))
    t_chr.rect(0, sector.size, fc=hw_colors[i], ec="white", lw=0.3)
    t_chr.text(label, sector.size / 2, color="white", size=7,
               fontweight="bold", adjust_rotation=True)
    t_chr.xticks_by_interval(
        100_000_000, outer=True, show_label=True,
        label_formatter=lambda v: f"{v/1e6:.0f}",
        label_size=4.5, line_kws=dict(lw=0.5),
    )

    n_win = len(gene_density[name])
    x_pos = np.array([min(w * WINDOW + WINDOW // 2, size) for w in range(n_win)],
                     dtype=float)

    t_gene = sector.add_track((80, 92), r_pad_ratio=0.05)
    t_gene.fill_between(x_pos, np.zeros(n_win), gene_density[name],
                        fc="#2166ac", alpha=0.85, lw=0)

    t_rep = sector.add_track((67, 79), r_pad_ratio=0.05)
    t_rep.fill_between(x_pos, np.zeros(n_win), repeat_density[name],
                       fc="#b2182b", alpha=0.75, lw=0)

# Homeologous WGD ribbons, one colour per homeologous PAIR so each of the 10
# duplicate pairs reads as a single colour across the figure.
pair_cmap = plt.get_cmap("tab10")
n_drawn = 0
for q, s, npairs in sorted(blocks, key=lambda b: b[2]):
    (qc, qs, qe), (sc, ss, se) = q, s
    qn, sn = f"Hw_{qc}", f"Hw_{sc}"
    if qn not in sector_map or sn not in sector_map:
        continue
    pid = pair_of.get(qc, pair_of.get(sc))
    color = pair_cmap(pid % 10) if pid is not None else "#999999"
    alpha = 0.30 if npairs < 30 else 0.55
    try:
        circos.link((qn, float(qs), float(qe)), (sn, float(ss), float(se)),
                    color=color, alpha=alpha, lw=0)
        n_drawn += 1
    except Exception:
        pass
print(f"  {n_drawn} ribbons drawn", flush=True)

fig = circos.plotfig(figsize=(15, 15))

legend_handles = [
    mpatches.Patch(color="#2166ac", label="Gene density (genes/Mb, 1 Mb windows)"),
    mpatches.Patch(color="#b2182b", label="Repeat density (relative, 1 Mb windows)"),
]
legend_handles += [
    mpatches.Patch(color=pair_cmap(i % 10), alpha=0.6,
                   label=f"{short(a)}–{short(b)}")
    for i, (a, b) in enumerate(homeolog_pairs)
]
fig.legend(handles=legend_handles, loc="upper center", ncol=6, fontsize=8.5,
           frameon=False, bbox_to_anchor=(0.5, -0.02),
           title=r"$\it{Halodule\ wrightii}$ — homeologous (WGD duplicate) scaffold pairs",
           title_fontsize=9.5)

png = os.path.join(OUT_DIR, "fig_circos_self.png")
pdf = os.path.join(OUT_DIR, "fig_circos_self.pdf")
fig.savefig(png, dpi=300, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
print(f"Wrote {png}\nWrote {pdf}", flush=True)
