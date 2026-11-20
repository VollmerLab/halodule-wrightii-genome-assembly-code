#!/usr/bin/env python3
"""
Sequence count, total span, N50 and largest scaffold of the assembly before and
after removal of the contaminant contigs, from the samtools .fai index.

Usage (from the repository root):
    python3 scripts/02_genome_qc/assembly_stats.py \
        resources/reference/halodule.chromosome.fa.fai \
        results/genome_qc/assembly_stats.tsv
"""
import os
import sys

EXCLUDE_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "..", "01_contamination", "excluded_contigs.tsv")


def load_excluded(path):
    with open(path) as f:
        next(f)
        return {line.split("\t")[0] for line in f if line.strip()}


def n50(lengths):
    lengths = sorted(lengths, reverse=True)
    half = sum(lengths) / 2
    running = 0
    for length in lengths:
        running += length
        if running >= half:
            return length
    return 0


def main(fai, out):
    exclude = load_excluded(EXCLUDE_TSV)
    before, after = [], []
    with open(fai) as f:
        for line in f:
            seq_id, length = line.split("\t")[0], int(line.split("\t")[1])
            before.append(length)
            if seq_id not in exclude:
                after.append(length)

    rows = [
        ("Sequences", len(before), len(after)),
        ("Total span (bp)", sum(before), sum(after)),
        ("N50 (bp)", n50(before), n50(after)),
        ("Largest scaffold (bp)", max(before), max(after)),
    ]
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w") as f:
        f.write("metric\tbefore_cleanup\tafter_cleanup\n")
        for label, b, a in rows:
            f.write(f"{label}\t{b}\t{a}\n")
            print(f"{label}: {b:,} -> {a:,}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
