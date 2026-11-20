#!/usr/bin/env python3
"""Convert GFF3 to JCVI-compatible BED format."""
import sys
import argparse
import re

def parse_attrs(attr_str):
    attrs = {}
    for field in attr_str.strip().split(";"):
        if "=" in field:
            k, v = field.split("=", 1)
            attrs[k.strip()] = v.strip()
    return attrs

def gff_to_bed(gff_in, bed_out, feature_type="mRNA", key="ID", strip_suffix=None, dedup=False):
    entries = []
    with open(gff_in) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, source, ftype, start, end, score, strand, phase, attrs_raw = parts
            if ftype != feature_type:
                continue
            attrs = parse_attrs(attrs_raw)
            name = attrs.get(key, attrs.get("Name", attrs.get("gene_id", "")))
            if not name:
                continue
            if strip_suffix:
                name = re.sub(strip_suffix, "", name)
            entries.append((chrom, int(start)-1, int(end), name, 0, strand))

    if dedup:
        seen = {}
        for chrom, start, end, name, score, strand in entries:
            if name not in seen:
                seen[name] = [chrom, start, end, name, score, strand]
            else:
                seen[name][1] = min(seen[name][1], start)
                seen[name][2] = max(seen[name][2], end)
        entries = [tuple(v) for v in seen.values()]

    entries.sort(key=lambda x: (x[0], x[1]))
    with open(bed_out, "w") as out:
        for e in entries:
            out.write(f"{e[0]}\t{e[1]}\t{e[2]}\t{e[3]}\t{e[4]}\t{e[5]}\n")
    print(f"Wrote {len(entries)} {feature_type} features to {bed_out}", file=sys.stderr)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("gff", help="Input GFF3 file")
    ap.add_argument("bed", help="Output BED file")
    ap.add_argument("--feature", default="mRNA", help="GFF feature type (default: mRNA)")
    ap.add_argument("--key", default="ID", help="Attribute key for gene name (default: ID)")
    ap.add_argument("--strip", default=None, help="Regex to strip from gene name")
    ap.add_argument("--dedup", action="store_true", help="Merge features with same name, keeping full span")
    args = ap.parse_args()
    gff_to_bed(args.gff, args.bed, args.feature, args.key, args.strip, args.dedup)
