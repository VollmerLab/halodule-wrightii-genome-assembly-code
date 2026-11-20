#!/usr/bin/env python3
"""
Per-species gene counts, percentage of genes assigned to orthogroups (orthogroups
with >= 2 genes) and number of species-specific orthogroups (>= 2 genes, all from
one species), from the 6-species OrthoFinder Orthogroups.txt.

Usage (from the repository root):
    python3 scripts/04_orthology_cafe5/pinifolia_orthogroup_stats.py \
        results/orthology/orthofinder_6species/results/Results_*/Orthogroups/Orthogroups.txt
"""
import sys
from collections import Counter

# Gene-ID prefix -> species
PREFIXES = {
    "Halpi": "Halodule_pinifolia",
    "rna-s": "Halodule_wrightii",
    "Cymno": "Cymodocea_nodosa",
    "Posoc": "Posidonia_oceanica",
    "Thate": "Thalassia_testudinum",
    "KMZ": "Zostera_marina",
}


def species_of(gene):
    for prefix, sp in PREFIXES.items():
        if gene.startswith(prefix):
            return sp
    raise ValueError(f"unknown gene prefix: {gene}")


def main(path):
    total, assigned, specific = Counter(), Counter(), Counter()
    with open(path) as f:
        for line in f:
            genes = line.split(":", 1)[1].split()
            counts = Counter(species_of(g) for g in genes)
            for sp, n in counts.items():
                total[sp] += n
                if len(genes) > 1:
                    assigned[sp] += n
            if len(counts) == 1 and len(genes) > 1:
                specific[next(iter(counts))] += 1

    print("species\tgenes\tgenes_in_orthogroups\tpct_in_orthogroups\tspecies_specific_orthogroups")
    for sp in sorted(total):
        print(f"{sp}\t{total[sp]}\t{assigned[sp]}\t{100 * assigned[sp] / total[sp]:.1f}\t{specific[sp]}")


if __name__ == "__main__":
    main(sys.argv[1])
