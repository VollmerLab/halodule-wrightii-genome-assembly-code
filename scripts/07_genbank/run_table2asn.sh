#!/bin/bash
# GenBank submission file (.sqn) from the cleaned assembly and the submission GFF3.
# Requires NCBI table2asn and a submission template (template.sbt, created at
# https://submit.ncbi.nlm.nih.gov/genbank/template/submission/).
set -euo pipefail
source config/paths.sh

OUT=results/genbank
mkdir -p "$OUT"
cp "$CLEAN_ASSEMBLY" "$OUT/submission.fsa"
python3 scripts/07_genbank/build_submission_gff.py
python3 scripts/07_genbank/make_chromosome_list.py

cd "$OUT"
table2asn -i submission.fsa -f submission.gff3 -t "${TEMPLATE_SBT:-template.sbt}" \
    -j "[organism=Halodule wrightii]" \
    -T -euk -J -c w -Z -V v -huge \
    -o submission.sqn
