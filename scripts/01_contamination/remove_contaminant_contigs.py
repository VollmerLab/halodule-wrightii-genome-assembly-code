#!/usr/bin/env python3
"""
Remove the sequences flagged EXCLUDE by FCS-GX (listed in excluded_contigs.tsv)
from the assembly. The output is the cleaned assembly used for Merqury and for
the GenBank submission.

Usage (from the repository root):
    python3 scripts/01_contamination/remove_contaminant_contigs.py \
        resources/reference/halodule.chromosome.fa \
        results/contamination/halodule.chromosome.cleaned.fa
"""
import os
import sys

EXCLUDE_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "excluded_contigs.tsv")


def load_excluded(path):
    with open(path) as f:
        next(f)
        return {line.split("\t")[0] for line in f if line.strip()}


def main(src, dst):
    exclude = load_excluded(EXCLUDE_TSV)
    os.makedirs(os.path.dirname(dst) or ".", exist_ok=True)
    kept = dropped = kept_bp = dropped_bp = 0
    cur_len, keep_cur, started = 0, True, False

    def close_record():
        nonlocal kept, dropped, kept_bp, dropped_bp
        if keep_cur:
            kept += 1
            kept_bp += cur_len
        else:
            dropped += 1
            dropped_bp += cur_len

    with open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                if started:
                    close_record()
                started = True
                keep_cur = line[1:].split()[0] not in exclude
                cur_len = 0
            else:
                cur_len += len(line.strip())
            if keep_cur:
                fout.write(line)
        if started:
            close_record()

    print(f"kept:    {kept} sequences, {kept_bp:,} bp")
    print(f"removed: {dropped} sequences, {dropped_bp:,} bp")
    assert dropped == len(exclude), f"expected to remove {len(exclude)}, removed {dropped}"


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
