#!/usr/bin/env python3
"""
Remove all annotation features on the contaminant contigs (excluded_contigs.tsv)
from the provider GFF3 and protein FASTA, and log the removed genes.

Usage (from the repository root):
    python3 scripts/01_contamination/filter_contaminated_annotation.py \
        GENE_DIR results/contamination
where GENE_DIR is the provider annotation directory
(result/annotation_result/02.gene).
"""
import os
import sys

EXCLUDE_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "excluded_contigs.tsv")
PREFIX = "seagrass_seagrass.Genome.V1"


def load_excluded(path):
    with open(path) as f:
        next(f)
        return {line.split("\t")[0] for line in f if line.strip()}


def parse_attr(attr_str, key):
    for token in attr_str.split(";"):
        token = token.strip()
        if token.startswith(key + "="):
            return token[len(key) + 1:]
    return None


def main(gene_dir, out_root):
    exclude = load_excluded(EXCLUDE_TSV)
    gff_src = os.path.join(gene_dir, PREFIX + ".gff3")
    pep_src = os.path.join(gene_dir, PREFIX + ".pep")
    out_dir = os.path.join(out_root, "annotation")
    os.makedirs(out_dir, exist_ok=True)
    gff_out = os.path.join(out_dir, PREFIX + ".gff3")
    pep_out = os.path.join(out_dir, PREFIX + ".pep")
    log_out = os.path.join(out_root, "excluded_genes.tsv")

    # GFF3: drop every feature whose seqid is an excluded contig
    removed_genes = []
    removed_mrna_ids = set()
    n_in = n_out = 0
    with open(gff_src) as fin, open(gff_out, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            n_in += 1
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[0] not in exclude:
                fout.write(line)
                n_out += 1
                continue
            if p[2] == "gene":
                gid = parse_attr(p[8], "ID")
                if gid:
                    removed_genes.append((gid, p[0], int(p[3]), int(p[4])))
            elif p[2] == "mRNA":
                rid = parse_attr(p[8], "ID")
                if rid:
                    removed_mrna_ids.add(rid)
    print(f"GFF3: {n_in:,} features in, {n_out:,} kept "
          f"({len(removed_genes)} genes, {len(removed_mrna_ids)} mRNAs removed)")

    # Protein FASTA: drop the proteins of the removed mRNAs
    n_seqs_in = n_seqs_out = 0
    write_this = False
    with open(pep_src) as fin, open(pep_out, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                n_seqs_in += 1
                write_this = line[1:].split()[0] not in removed_mrna_ids
                n_seqs_out += write_this
            if write_this:
                fout.write(line)
    print(f"proteins: {n_seqs_in:,} in, {n_seqs_out:,} kept")

    with open(log_out, "w") as f:
        f.write("gene_id\tcontig\tstart\tend\n")
        for gid, contig, start, end in sorted(removed_genes, key=lambda r: (r[1], r[2])):
            f.write(f"{gid}\t{contig}\t{start}\t{end}\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
