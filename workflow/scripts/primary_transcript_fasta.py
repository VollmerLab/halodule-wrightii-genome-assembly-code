#!/usr/bin/env python3
"""
primary_transcript_fasta.py — collapse a protein multi-FASTA to one (longest) protein
per gene, i.e. the primary-transcript set.

Gene identity = the FASTA header with the trailing ".<isoform_number>" stripped
(matches the provider annotation's `rna-sseNNNNN.M` mRNA IDs, whose stem `rna-sseNNNNN` is the
gene). For each gene, keep the isoform with the longest protein sequence.

Usage:
    python workflow/scripts/primary_transcript_fasta.py in.pep out.primary.fa
"""
import re
import sys


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(buf)
            name, buf = line[1:].strip().split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def main():
    src, out = sys.argv[1], sys.argv[2]
    best = {}  # gene stem -> (header, seq) with the longest seq
    n_in = 0
    for h, s in read_fasta(src):
        n_in += 1
        stem = re.sub(r"\.[0-9]+$", "", h)
        if stem not in best or len(s) > len(best[stem][1]):
            best[stem] = (h, s)
    with open(out, "w") as o:
        for _stem, (h, s) in best.items():
            o.write(f">{h}\n{s}\n")
    print(f"input isoforms: {n_in}  genes (kept): {len(best)}  -> {out}")


if __name__ == "__main__":
    main()
