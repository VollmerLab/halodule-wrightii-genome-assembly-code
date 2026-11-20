#!/usr/bin/env python3
"""
Chromosome / unplaced-scaffold assignment table for the GenBank submission:
Superscaffold1-20 = chromosomes 1-20, all other sequences unplaced.

Usage (from the repository root):
    python3 scripts/07_genbank/make_chromosome_list.py
"""
import os

FAI = "resources/reference/halodule.chromosome.fa.fai"
OUT = "results/genbank/chromosome_list.tsv"

EXCLUDED = {"unanchor48", "unanchor49", "unanchor54"}  # FCS-GX contaminant contigs


def main():
    rows = []
    with open(FAI) as f:
        for line in f:
            seq_id, length = line.split("\t")[0], int(line.split("\t")[1])
            if seq_id in EXCLUDED:
                continue
            if seq_id.startswith("Superscaffold"):
                chr_num = int(seq_id.replace("Superscaffold", ""))
                rows.append((seq_id, length, "chromosome", str(chr_num)))
            else:
                rows.append((seq_id, length, "unplaced_scaffold", ""))

    rows.sort(key=lambda r: (r[2] != "chromosome", int(r[3]) if r[3] else 0, r[0]))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write("sequence_id\tlength_bp\tlocation\tchromosome\n")
        for seq_id, length, location, chr_num in rows:
            f.write(f"{seq_id}\t{length}\t{location}\t{chr_num}\n")

    n_chr = sum(1 for r in rows if r[2] == "chromosome")
    n_unplaced = sum(1 for r in rows if r[2] == "unplaced_scaffold")
    print(f"{n_chr} chromosomes, {n_unplaced} unplaced scaffolds -> {OUT}")
    assert n_chr == 20
    assert n_chr + n_unplaced == 99


if __name__ == "__main__":
    main()
