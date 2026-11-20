#!/usr/bin/env python3
"""
cafe5_fdr_correction.py — Apply Benjamini-Hochberg FDR correction to CAFE5's per-family
p-values (Base_family_results.txt), since testing thousands of families at raw p<0.05
gives ~5% false positives by chance alone.

Usage:
    python workflow/scripts/cafe5_fdr_correction.py \
        --in results/orthology/cafe5/Base_family_results.txt \
        --out results/orthology/cafe5/Base_family_results_FDR.tsv
"""
import argparse
import csv


def benjamini_hochberg(pvals):
    """pvals: list of floats. Returns q-values in the same order."""
    n = len(pvals)
    indexed = sorted(range(n), key=lambda i: pvals[i])  # ascending; sorted position k -> rank k+1
    qvals = [0.0] * n
    prev_min = 1.0
    for rank in range(n, 0, -1):
        i = indexed[rank - 1]
        q = pvals[i] * n / rank
        prev_min = min(prev_min, q)
        qvals[i] = prev_min
    return qvals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="infile", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--alpha", type=float, default=0.05)
    args = ap.parse_args()

    rows = list(csv.reader(open(args.infile), delimiter="\t"))
    data = rows[1:]
    pvals = [float(r[1]) for r in data]
    qvals = benjamini_hochberg(pvals)

    n = len(data)
    n_raw = sum(1 for p in pvals if p < args.alpha)
    n_fdr = sum(1 for q in qvals if q < args.alpha)
    print(f"Total families tested: {n}")
    print(f"Raw p<{args.alpha}: {n_raw} ({100*n_raw/n:.1f}%)")
    print(f"BH-FDR q<{args.alpha}: {n_fdr} ({100*n_fdr/n:.1f}%)")

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["FamilyID", "pvalue", "qvalue_BH", f"significant_p{args.alpha}",
                    f"significant_qFDR{args.alpha}"])
        for r, q in zip(data, qvals):
            w.writerow([r[0], r[1], f"{q:.6g}", r[2], "y" if q < args.alpha else "n"])
    print(f"Wrote: {args.out}")


if __name__ == "__main__":
    main()
