#!/usr/bin/env python3
"""
Build a table2asn-ready GFF3 from the cleaned protein-coding annotation plus the
provider's ncRNA calls (tRNA/rRNA/snRNA/miRNA), with:
  - ##gff-version 3 / ##sequence-region pragmas
  - locus_tag (HWRI_######, sequential in genomic order)
  - gene_biotype on every gene
  - product on every mRNA/tRNA/rRNA/ncRNA, from all_fun_ann.xls (protein-coding)
    or the ncRNA annotation (tRNA type / rRNA type / Rfam hit name)
  - transcript_id / protein_id on every mRNA/CDS

Usage (from the repository root, with HALODULE_ANNOTATION set to the provider
annotation directory; set by the Snakefile):
    python3 workflow/scripts/build_submission_gff.py
"""
import os
import re
import html
from collections import defaultdict

# GFF3 attribute values must have reserved characters percent-encoded
# (https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md).
_GFF3_ESCAPE = {";": "%3B", "=": "%3D", "&": "%26", ",": "%2C",
                "\t": "%09", "\n": "%0A", "\r": "%0D"}


def gff3_escape(v):
    return "".join(_GFF3_ESCAPE.get(c, c) for c in v)

ANNOT_DIR = os.environ["HALODULE_ANNOTATION"]
PROTEIN_GFF3 = "results/contamination/annotation/seagrass_seagrass.Genome.V1.gff3"
FUN_ANN = f"{ANNOT_DIR}/04.function/all_fun_ann.xls"
NCRNA_DIR = f"{ANNOT_DIR}/03.ncRNA"
FAI = "resources/reference/halodule.chromosome.fa.fai"
OUT = "results/genbank/submission.gff3"
LOCUS_PREFIX = "HWRI"

EXCLUDED_CONTIGS = {"unanchor48", "unanchor49", "unanchor54"}  # FCS-GX contaminant contigs
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def parse_attrs(s):
    d = {}
    for field in s.strip().rstrip(";").split(";"):
        field = field.strip()
        if "=" in field:
            k, v = field.split("=", 1)
            d[k] = v
    return d


def fmt_attrs(d):
    return ";".join(f"{k}={gff3_escape(str(v))}" for k, v in d.items() if v is not None)


# ---------------------------------------------------------------------------
# 1. Sequence region lengths, excluding the contaminant contigs.
# ---------------------------------------------------------------------------
seq_lengths = {}
with open(FAI) as f:
    for line in f:
        p = line.split("\t")
        if p[0] in EXCLUDED_CONTIGS:
            continue
        seq_lengths[p[0]] = int(p[1])
print(f"[1] {len(seq_lengths):,} sequences from .fai (3 contamination contigs excluded)")

# ---------------------------------------------------------------------------
# 2. Functional annotation lookup: mRNA id -> product string.
#    Swissprot description, else NR, else "hypothetical protein".
# ---------------------------------------------------------------------------
def truncate_secondary_hits(desc):
    # NR/TrEMBL titles can concatenate several hits ("<desc> [sp] &gt;ACC <desc2> ...");
    # keep only the first.
    return re.split(r"\s*(?:&gt;|>)\s*[A-Za-z0-9_.]+", desc, maxsplit=1)[0].strip()


def decode_entities(desc):
    return html.unescape(desc)


def strip_predicted_prefix(desc):
    # "PREDICTED:" is a RefSeq-internal prefix
    return re.sub(r"^\s*PREDICTED:\s*", "", desc, flags=re.IGNORECASE)


def declutter_hyphen_lists(desc):
    # "X-, Y- and Z-rich protein" -> "X/Y/Z-rich protein"
    desc = re.sub(r"(\w)-,\s+and\s+", r"\1/", desc)
    desc = re.sub(r"(\w)-,\s*", r"\1/", desc)
    desc = re.sub(r"(\w)-\s+and\s+", r"\1/", desc)
    return desc


def balance_parens(desc):
    # close a single unbalanced "(" left in an NR title
    o, c = desc.count("("), desc.count(")")
    if o == c + 1:
        desc = desc + ")"
    return desc


def strip_truncation(desc):
    # drop a trailing hyphen from a truncated name; None -> fall back to the next source
    desc = re.sub(r"-+\s*$", "", desc).strip()
    if not desc or desc.rstrip(":").strip().upper() in ("PREDICTED", ""):
        return None
    return desc


def clean_swissprot(desc):
    # "Uncharacterized protein HI_0077 OS=Anthurium amnicola OX=... GN=... PE=... SV=..."
    desc = decode_entities(desc)
    desc = truncate_secondary_hits(desc)
    m = re.match(r"^(.*?)\s+OS=", desc)
    desc = (m.group(1).strip() if m else desc.strip())
    desc = strip_predicted_prefix(desc)
    desc = declutter_hyphen_lists(desc)
    return strip_truncation(desc)


def clean_nr(desc):
    # "hypothetical protein LUZ63_017484 [Rhynchospora breviuscula] &gt;ACC2 ..."
    desc = decode_entities(desc)
    desc = truncate_secondary_hits(desc)
    desc = re.sub(r"\s*\[[^\]]+\]\s*$", "", desc).strip()  # drop trailing [species]
    desc = balance_parens(desc)
    desc = strip_predicted_prefix(desc)
    desc = declutter_hyphen_lists(desc)
    return strip_truncation(desc)


# Systematic identifiers (locus tags, gene IDs, ORF names) copied from the hit
# title are removed from product names, following NCBI product-name guidance.
# Numbers that are part of a gene/family symbol (e.g. "Cytochrome P450 703A2")
# are kept.
_ID_TOKEN = re.compile(
    r"""\b(?:
        LOC\d+                                       # NCBI LOC gene id
      | At[1-5CM]g\d{4,6}                             # Arabidopsis AGI locus
      | Os\d{1,2}g\d{6,7}                              # rice gene id
      | Y[A-P][LR]\d{3}[CW](?:-[AB])?                   # yeast systematic ORF name, e.g. YOR059C
      | CG\d{3,5}                                       # Drosophila CG gene id
      | Rv\d{3,4}[A-Za-z]?                               # M. tuberculosis Rv locus tag
      | [A-Za-z]{2,10}[0-9]{0,6}_[A-Za-z0-9]{2,24}        # WGS-center-style systematic id w/ underscore
      | [A-Z][A-Za-z0-9]{1,8}\.\d{1,4}[a-z]?               # dot-notation systematic id, e.g. C337.03
    )(?:-like)?\b""",
    re.VERBOSE,
)
_GENERIC_HEAD = re.compile(r"^(hypothetical protein|uncharacterized protein)\b", re.IGNORECASE)
_PROBABLY_PREFIX = re.compile(r"^\s*Probably\s+", re.IGNORECASE)
# Database-record tags from the hit title ("TPA_asm:", "LOW QUALITY PROTEIN:",
# trailing ", partial"), which describe the hit, not this protein.
_DB_META_PREFIX = re.compile(r"^\s*(?:TPA(?:_[A-Za-z]+)?:|LOW QUALITY PROTEIN:)\s*", re.IGNORECASE)
_PARTIAL_SUFFIX = re.compile(r"(?:,\s*|\s+)\(?partial\)?\s*$", re.IGNORECASE)
# Names with a database/locus identifier not covered by _ID_TOKEN, or with "pseudo"
_EXACT_RENAME = {
    "Pseudo histidine-containing phosphotransfer protein 2":
        "histidine-containing phosphotransfer family protein",
    "5-formyltetrahydrofolate cyclo-ligase-like protein COG0212":
        "5-formyltetrahydrofolate cyclo-ligase-like protein",
    "YbeD/HP0495-like protein": "YbeD-like protein",
    "putative plant/F10N7-170 protein": "hypothetical protein",
}


def strip_db_meta(desc):
    prev = None
    while prev != desc:
        prev = desc
        desc = _DB_META_PREFIX.sub("", desc)
        desc = _PARTIAL_SUFFIX.sub("", desc).strip()
    return _EXACT_RENAME.get(desc, desc)


def strip_systematic_ids_and_hedges(desc):
    desc = strip_db_meta(desc)
    if not desc:
        return "hypothetical protein"
    new_desc = _PROBABLY_PREFIX.sub("", desc)
    if new_desc != desc and new_desc and new_desc[0].islower():
        new_desc = new_desc[0].upper() + new_desc[1:]
    desc = new_desc

    if _GENERIC_HEAD.match(desc):
        return "hypothetical protein"
    if desc.lower() in ("partial", "complete", "fragment", "unknown"):
        return "hypothetical protein"
    if " " not in desc and len(re.findall(r"[A-Za-z]+|\d+", desc)) >= 4:
        # a single accession-like token (e.g. BnaC05g48890D) with no descriptive text
        return "hypothetical protein"

    stripped = _ID_TOKEN.sub("", desc)
    if stripped == desc:
        return desc

    s = stripped
    s = re.sub(r"\s+", " ", s)
    s = re.sub(r"\s+,", ",", s)
    s = re.sub(r",\s*,", ",", s)
    s = re.sub(r",\s*$", "", s)
    s = re.sub(r"^\s*[,:]\s*", "", s)
    s = re.sub(r"\(\s*\)", "", s)
    s = s.strip(" -/")
    s = s.strip()
    if not s or s.lower() in ("partial", "complete", "fragment", "unknown"):
        return "hypothetical protein"
    return s


product_lookup = {}
with open(FUN_ANN, encoding="utf-8", errors="replace") as f:
    header = f.readline().rstrip("\n").split("\t")
    idx = {name: i for i, name in enumerate(header)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) <= max(idx.values()):
            continue
        mrna_id = p[idx["Gene name"]]
        sp = p[idx["Swissprot"]]
        nr = p[idx["NR"]]
        prod = None
        if sp and sp != "-":
            prod = clean_swissprot(sp)
        if prod is None and nr and nr != "-":
            prod = clean_nr(nr)
        if prod is not None:
            product_lookup[mrna_id] = strip_systematic_ids_and_hedges(prod)
        # else: "hypothetical protein" at write time
print(f"[2] {len(product_lookup):,} mRNAs with a Swissprot/NR-derived product name")

# ---------------------------------------------------------------------------
# 3. Parse the cleaned protein-coding GFF3 into gene -> children.
# ---------------------------------------------------------------------------
genes = {}        # gene_id -> gene feature dict (seqid, start, end, strand, line_fields)
mrnas_of = defaultdict(list)   # gene_id -> [mrna_id, ...]
children_of = defaultdict(list)  # mrna_id -> [(featuretype, fields, attrs), ...]
mrna_feat = {}     # mrna_id -> fields

with open(PROTEIN_GFF3) as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        seqid, source, ftype, start, end, score, strand, phase, attrs_s = p
        attrs = parse_attrs(attrs_s)
        if ftype == "gene":
            gid = attrs["ID"]
            genes[gid] = dict(seqid=seqid, source=source, start=int(start), end=int(end),
                               score=score, strand=strand, phase=phase, attrs=attrs)
        elif ftype == "mRNA":
            mid = attrs["ID"]
            pid = attrs["Parent"]
            mrna_feat[mid] = dict(seqid=seqid, source=source, start=int(start), end=int(end),
                                   score=score, strand=strand, phase=phase, attrs=attrs)
            mrnas_of[pid].append(mid)
        elif ftype in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR"):
            pid = attrs["Parent"]
            children_of[pid].append((ftype, seqid, source, start, end, score, strand, phase, attrs))

print(f"[3] {len(genes):,} protein-coding genes, {len(mrna_feat):,} mRNAs parsed")

# ---------------------------------------------------------------------------
# 3b. Drop single-isoform genes whose only mRNA has a CDS structure identical
#     to an isoform of another gene (duplicate features); the isoform is kept
#     under the other gene.
# ---------------------------------------------------------------------------
def cds_signature(mid):
    seqid = mrna_feat[mid]["seqid"]
    coords = tuple(sorted((int(s), int(e)) for (ftype, _s, _so, s, e, _sc, _st, _ph, _a) in children_of[mid] if ftype == "CDS"))
    return (seqid, coords)


sig_to_genes = defaultdict(set)
for gid, mids in mrnas_of.items():
    for mid in mids:
        sig_to_genes[cds_signature(mid)].add(gid)

genes_to_drop = set()
for gid, mids in mrnas_of.items():
    if len(mids) != 1:
        continue
    if sig_to_genes[cds_signature(mids[0])] - {gid}:
        genes_to_drop.add(gid)

for gid in genes_to_drop:
    for mid in mrnas_of[gid]:
        del mrna_feat[mid]
        del children_of[mid]
    del mrnas_of[gid]
    del genes[gid]

print(f"[3b] dropped {len(genes_to_drop)} redundant single-isoform gene(s) "
      f"whose only mRNA duplicated an isoform already annotated under a "
      f"different gene: {sorted(genes_to_drop)}")

# CDS interval index (per seqid), used to drop tRNA calls overlapping coding sequence
cds_intervals = defaultdict(list)
for pid, kids in children_of.items():
    for (ftype, seqid, source, start, end, score, strand, phase, attrs) in kids:
        if ftype == "CDS":
            cds_intervals[seqid].append((int(start), int(end)))
for seqid in cds_intervals:
    cds_intervals[seqid].sort()


def overlaps_cds(seqid, start, end):
    for s, e in cds_intervals.get(seqid, []):
        if s > end:
            break
        if e >= start:
            return True
    return False


# ---------------------------------------------------------------------------
# 4. Parse ncRNA GFFs -> single-exon genes, one RNA child each.
# ---------------------------------------------------------------------------
ncrna_genes = []  # list of dicts: seqid,start,end,strand,rna_type,product,source
n_trna_nonstandard = 0
n_trna_cds_overlap = 0


def load_trna():
    global n_trna_nonstandard, n_trna_cds_overlap
    out = []
    with open(f"{NCRNA_DIR}/tRNA.gff") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            seqid, source, ftype, start, end, score, strand, phase, attrs_s = p
            if seqid not in seq_lengths:
                continue
            a = parse_attrs(attrs_s)
            aatype = a.get("Type", "Xxx")
            # Undet/Sup tRNAs have no standard amino acid
            if aatype in ("Undet", "Sup"):
                n_trna_nonstandard += 1
                continue
            start_i, end_i = int(start), int(end)
            if overlaps_cds(seqid, start_i, end_i):
                n_trna_cds_overlap += 1
                continue
            anticodon = a.get("Anti-codon", "")
            out.append(dict(seqid=seqid, start=start_i, end=end_i, strand=strand,
                             rna_type="tRNA", source="tRNAscan-SE",
                             product=f"tRNA-{aatype}" + (f" (anticodon {anticodon})" if anticodon else "")))
    return out


MIN_5S_LEN = 105    # minimum 5S rRNA length
MIN_28S_LEN = 3300  # minimum 28S rRNA length


def load_rrna():
    raw = []
    with open(f"{NCRNA_DIR}/rRNA.gff") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            seqid, source, ftype, start, end, score, strand, phase, attrs_s = p
            if seqid not in seq_lengths:
                continue
            a = parse_attrs(attrs_s)
            rid = a.get("ID", "")
            m = re.search(r"rRNA_(\d+S)_", rid)
            rtype = m.group(1) if m else "rRNA"
            start_i, end_i = int(start), int(end)
            raw.append(dict(seqid=seqid, start=start_i, end=end_i, strand=strand,
                             rna_type="rRNA", source="RNAmmer-1.2", rtype=rtype,
                             product=f"{rtype} ribosomal RNA"))

    # Drop short 5S and 28S calls
    before = len(raw)
    raw = [r for r in raw if not (
        (r["rtype"] == "5S" and (r["end"] - r["start"] + 1) < MIN_5S_LEN) or
        (r["rtype"] == "28S" and (r["end"] - r["start"] + 1) < MIN_28S_LEN)
    )]
    n_short = before - len(raw)

    # Overlapping rRNA pairs on the same sequence: keep the longer call
    raw.sort(key=lambda r: (r["seqid"], r["start"]))
    keep = []
    n_overlap = 0
    i = 0
    while i < len(raw):
        if i + 1 < len(raw) and raw[i]["seqid"] == raw[i + 1]["seqid"] and raw[i + 1]["start"] <= raw[i]["end"]:
            a, b = raw[i], raw[i + 1]
            keep.append(a if (a["end"] - a["start"]) >= (b["end"] - b["start"]) else b)
            n_overlap += 2
            i += 2
        else:
            keep.append(raw[i])
            i += 1

    print(f"    rRNA: excluded {n_short} short 5S/28S calls and "
          f"{n_overlap} features in {n_overlap // 2} overlapping pairs (kept the longer of each)")
    return [{k: v for k, v in r.items() if k != "rtype"} for r in keep]


def load_rfam(path, rna_type, source):
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            seqid, source_col, ftype, start, end, score, strand, phase, attrs_s = p
            if seqid not in seq_lengths:
                continue
            a = parse_attrs(attrs_s)
            ann = decode_entities(a.get("Annotation", rna_type).strip('"'))
            out.append(dict(seqid=seqid, start=int(start), end=int(end), strand=strand,
                             rna_type=rna_type, source=source, product=ann))
    return out


ncrna_genes += load_trna()
ncrna_genes += load_rrna()
ncrna_genes += load_rfam(f"{NCRNA_DIR}/snRNA.gff", "snRNA", "cmsearch/Rfam")
ncrna_genes += load_rfam(f"{NCRNA_DIR}/miRNA.gff", "miRNA", "cmsearch/Rfam")
print(f"[4] {len(ncrna_genes):,} ncRNA genes loaded (tRNA/rRNA/snRNA/miRNA); "
      f"excluded {n_trna_nonstandard} non-standard-AA tRNAs (Undet/Sup) and "
      f"{n_trna_cds_overlap} tRNAs overlapping a CDS")

# ---------------------------------------------------------------------------
# 5. Assign locus_tags in genomic order: protein-coding genes first, then
#    ncRNA genes, continuing the same numbering.
# ---------------------------------------------------------------------------
gene_order = sorted(genes.keys(), key=lambda g: (genes[g]["seqid"], genes[g]["start"]))
ncrna_genes.sort(key=lambda g: (g["seqid"], g["start"]))

locus_tag_of = {}
n = 0
for gid in gene_order:
    n += 1
    locus_tag_of[gid] = f"{LOCUS_PREFIX}_{n:06d}"
ncrna_locus_start = n
for g in ncrna_genes:
    n += 1
    g["locus_tag"] = f"{LOCUS_PREFIX}_{n:06d}"
print(f"[5] {n:,} locus_tags assigned ({LOCUS_PREFIX}_000001..{LOCUS_PREFIX}_{n:06d}); "
      f"ncRNA genes start at {LOCUS_PREFIX}_{ncrna_locus_start+1:06d}")

# ---------------------------------------------------------------------------
# 6. Write the output GFF3.
# ---------------------------------------------------------------------------
lines = ["##gff-version 3"]
for seqid in sorted(seq_lengths):
    lines.append(f"##sequence-region {seqid} 1 {seq_lengths[seqid]}")

n_no_product = 0
for gid in gene_order:
    g = genes[gid]
    lt = locus_tag_of[gid]
    gene_attrs = {"ID": gid, "locus_tag": lt, "gene_biotype": "protein_coding"}
    lines.append("\t".join([g["seqid"], g["source"], "gene", str(g["start"]), str(g["end"]),
                             g["score"], g["strand"], g["phase"], fmt_attrs(gene_attrs)]))
    for mid in mrnas_of[gid]:
        m = mrna_feat[mid]
        product = product_lookup.get(mid, "hypothetical protein")
        if mid not in product_lookup:
            n_no_product += 1
        # gnl|<db>|<local id> identifiers; one protein_id per mRNA, shared by all its CDS segments
        transcript_id = f"gnl|{LOCUS_PREFIX}|{mid}"
        protein_id = f"gnl|{LOCUS_PREFIX}|{mid.replace('rna-', 'cds-', 1)}"
        mrna_attrs = {"ID": mid, "Parent": gid, "locus_tag": lt, "product": product,
                      "transcript_id": transcript_id}
        lines.append("\t".join([m["seqid"], m["source"], "mRNA", str(m["start"]), str(m["end"]),
                                 m["score"], m["strand"], m["phase"], fmt_attrs(mrna_attrs)]))
        for (ftype, seqid, source, start, end, score, strand, phase, attrs) in children_of[mid]:
            child_attrs = {"ID": attrs.get("ID"), "Parent": mid}
            if ftype == "CDS":
                child_attrs["product"] = product
                child_attrs["protein_id"] = protein_id
                child_attrs["transcript_id"] = transcript_id
            lines.append("\t".join([seqid, source, ftype, start, end, score, strand, phase,
                                     fmt_attrs(child_attrs)]))

for i, g in enumerate(ncrna_genes, start=1):
    lt = g["locus_tag"]
    gid = f"gene-ncrna-{i:05d}"
    rid = f"{g['rna_type'].lower()}-{i:05d}"
    biotype = g["rna_type"] if g["rna_type"] in ("tRNA", "rRNA") else "ncRNA"
    gene_attrs = {"ID": gid, "locus_tag": lt, "gene_biotype": biotype}
    lines.append("\t".join([g["seqid"], g["source"], "gene", str(g["start"]), str(g["end"]),
                             ".", g["strand"], ".", fmt_attrs(gene_attrs)]))
    rna_ftype = g["rna_type"] if g["rna_type"] in ("tRNA", "rRNA") else "ncRNA"
    rna_attrs = {"ID": rid, "Parent": gid, "locus_tag": lt, "product": g["product"]}
    if rna_ftype == "ncRNA":
        rna_attrs["ncRNA_class"] = g["rna_type"]
    lines.append("\t".join([g["seqid"], g["source"], rna_ftype, str(g["start"]), str(g["end"]),
                             ".", g["strand"], ".", fmt_attrs(rna_attrs)]))
    exon_attrs = {"ID": f"exon-{rid}", "Parent": rid}
    lines.append("\t".join([g["seqid"], g["source"], "exon", str(g["start"]), str(g["end"]),
                             ".", g["strand"], ".", fmt_attrs(exon_attrs)]))

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")

print(f"[6] Wrote {OUT}")
print(f"    protein-coding genes: {len(gene_order):,}  (of which {n_no_product:,} mRNAs fell back to "
      f"'hypothetical protein' -- no Swissprot/NR hit)")
print(f"    ncRNA genes: {len(ncrna_genes):,}")
print(f"    total genes: {len(gene_order) + len(ncrna_genes):,}")
