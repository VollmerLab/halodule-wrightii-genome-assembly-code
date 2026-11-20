#!/usr/bin/env python3
"""
Formal GO / InterPro / Pfam enrichment for the H. wrightii-driven CAFE5 gene-family
expansions (one protein per gene).

Unit of analysis = the gene FAMILY (orthogroup), NOT the individual gene. Genes within
an expanded family are co-annotated paralogs, so gene-level enrichment double-counts them
and inflates significance (a single 50-copy NB-ARC family would inject 50 correlated hits).
Counting each family once removes that non-independence and directly answers "which kinds
of gene families are preferentially expanding in H. wrightii".

Foreground : families that are FDR-significant (q<0.05) AND expanded on the H. wrightii
             branch (Base_change.tab column > 0).
Background : all orthogroups containing >=1 annotated H. wrightii gene (the analysed
             universe). A family "carries" a term if any of its H. wrightii genes does.
Test       : per-term one-sided Fisher's exact (enrichment), Benjamini-Hochberg FDR.

Usage:
    python cafe5_go_enrichment.py CHANGE.tab FDR.tsv Orthogroups.tsv \
        GO.result.xls InterPro.result.xls OUTDIR [species=Halodule_wrightii]
"""
import sys, os, csv
from collections import defaultdict
import numpy as np
from scipy.stats import fisher_exact

change_tab, fdr_tsv, ortho_tsv, go_xls, ipr_xls, outdir = sys.argv[1:7]
SPECIES = sys.argv[7] if len(sys.argv) > 7 else "Halodule_wrightii"
MIN_FG, MIN_BG = 3, 5          # a term must hit >=3 foreground and >=5 background families
os.makedirs(outdir, exist_ok=True)


def bh_fdr(pvals):
    p = np.asarray(pvals, float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


# --- 1. FDR-significant families -------------------------------------------
fdr_sig = set()
with open(fdr_tsv) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row.get("significant_qFDR0.05", "n").strip().lower() == "y":
            fdr_sig.add(row["FamilyID"])

# --- 2. H. wrightii branch change per family -------------------------------
with open(change_tab) as f:
    header = f.readline().rstrip("\n").split("\t")
    hcol = next(i for i, c in enumerate(header) if c.startswith(SPECIES))
    hw_change = {}
    for line in f:
        p = line.rstrip("\n").split("\t")
        hw_change[p[0]] = int(p[hcol])

driven = {fam for fam in fdr_sig if hw_change.get(fam, 0) > 0}

# --- 3. Family -> H. wrightii genes ----------------------------------------
with open(ortho_tsv) as f:
    oh = f.readline().rstrip("\n").split("\t")
    scol = oh.index(SPECIES)
    fam_genes, all_hw_genes = {}, set()
    for line in f:
        p = line.rstrip("\n").split("\t")
        og = p[0]
        genes = [g.strip() for g in p[scol].split(",") if g.strip()] if scol < len(p) else []
        fam_genes[og] = genes
        all_hw_genes.update(genes)

# family-level foreground/background (background = orthogroups with >=1 H. wrightii gene)
fg_families = {f for f in driven if fam_genes.get(f)}
bg_families = {og for og, gs in fam_genes.items() if gs}
print(f"[families] FDR-sig={len(fdr_sig)}  H.wrightii-driven expansions(foreground)={len(fg_families)}")
print(f"[families] background universe (orthogroups w/ H.wrightii gene)={len(bg_families)}")
print(f"[genes]    genes in foreground families={sum(len(fam_genes[f]) for f in fg_families)}")

# --- 4. Annotations --------------------------------------------------------
go_map, go_name = defaultdict(set), {}
with open(go_xls) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        gene = parts[0]
        for tok in parts[1].split(";"):
            if tok.startswith("GO:"):
                gid, _, name = tok.partition("|")
                go_map[gene].add(gid)
                go_name[gid] = name

ipr_map, ipr_name = defaultdict(set), {}
pfam_map, pfam_name = defaultdict(set), {}
with open(ipr_xls) as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        g = row["query_id"]
        ipr = row.get("interpro_ID", "").strip()
        if ipr and ipr != "-":
            ipr_map[g].add(ipr)
            ipr_name[ipr] = row.get("interpro_name", "").strip()
        pf = row.get("pfam_ID", "").strip()
        if pf and pf != "-":
            pfam_map[g].add(pf)
            pfam_name[pf] = row.get("pfam_name", "").strip()


def family_terms(og, ann_map):
    """Union of annotation terms across a family's H. wrightii genes."""
    ts = set()
    for g in fam_genes.get(og, []):
        ts |= ann_map.get(g, set())
    return ts


def enrich(ann_map, name_map, label):
    # universe = background FAMILIES carrying >=1 annotation of this type
    fam_ann = {og: family_terms(og, ann_map) for og in bg_families}
    bg = [og for og in bg_families if fam_ann[og]]
    fg = [og for og in fg_families if fam_ann.get(og)]
    N, n = len(bg), len(fg)
    term_bg, term_fg = defaultdict(int), defaultdict(int)
    for og in bg:
        for t in fam_ann[og]:
            term_bg[t] += 1
    for og in fg:
        for t in fam_ann[og]:
            term_fg[t] += 1
    rows, pvals = [], []
    for t, K in term_bg.items():
        k = term_fg.get(t, 0)
        if k < MIN_FG or K < MIN_BG:
            continue
        # 2x2 over FAMILIES: [[k, n-k], [K-k, N-n-(K-k)]]
        table = [[k, n - k], [K - k, N - n - (K - k)]]
        _, p = fisher_exact(table, alternative="greater")
        fold = (k / n) / (K / N)
        rows.append([t, name_map.get(t, ""), k, n, K, N, round(fold, 3), p])
        pvals.append(p)
    if rows:
        q = bh_fdr(pvals)
        for i, r in enumerate(rows):
            r.append(q[i])
        rows.sort(key=lambda r: (r[-1], -r[6]))
    out = os.path.join(outdir, f"{label}_enrichment.tsv")
    with open(out, "w") as fo:
        fo.write("term\tname\tfg_families_with\tfg_total\tbg_families_with\tbg_total\t"
                 "fold_enrichment\tpvalue\tqvalue_BH\n")
        for r in rows:
            fo.write("\t".join(str(x) for x in r) + "\n")
    sig = [r for r in rows if r[-1] < 0.05]
    print(f"[{label}] tested={len(rows)}  enriched q<0.05={len(sig)}  -> {out}")
    return sig


go_sig = enrich(go_map, go_name, "GO")
ipr_sig = enrich(ipr_map, ipr_name, "InterPro")
pfam_sig = enrich(pfam_map, pfam_name, "Pfam")

# --- 5. Figure: top enriched GO + InterPro terms ---------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def topbar(ax, sig, title, color, topn=15):
    s = sig[:topn][::-1]
    if not s:
        ax.set_visible(False)
        return
    labels = [f"{r[1][:44]} ({r[0]})" if r[1] else r[0] for r in s]
    folds = [r[6] for r in s]
    qs = [r[-1] for r in s]
    y = np.arange(len(s))
    ax.barh(y, folds, color=color, alpha=0.85)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xlabel("Fold enrichment (foreground / background)")
    ax.set_title(title, fontsize=10)
    for i, (fold, q) in enumerate(zip(folds, qs)):
        ax.text(fold, i, f"  q={q:.1e}", va="center", fontsize=6.5)
    ax.spines[["top", "right"]].set_visible(False)


fig, axes = plt.subplots(1, 2, figsize=(15, 6.5))
topbar(axes[0], go_sig, f"GO terms enriched in H. wrightii-driven expansions\n"
       f"({len(go_sig)} terms q<0.05)", "#4C9A8E")
topbar(axes[1], ipr_sig, f"InterPro domains enriched\n({len(ipr_sig)} domains q<0.05)",
       "#C2703D")
fig.tight_layout()
figpath = os.path.join(outdir, "fig_cafe5_enrichment.png")
fig.savefig(figpath, dpi=300, bbox_inches="tight")
fig.savefig(figpath.replace(".png", ".pdf"))
print(f"[figure] {figpath}")
