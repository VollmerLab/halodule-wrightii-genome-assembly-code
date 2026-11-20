#!/bin/bash
# GO / InterPro / Pfam enrichment of the gene families significantly expanded
# on the H. wrightii branch (family-level Fisher's exact tests, BH correction).
# Also writes the enrichment figure.
# Environment: workflow/envs/analysis.yaml
set -euo pipefail
source config/paths.sh

OF=$(ls -d results/orthology/orthofinder/results/Results_* | head -1)

python3 workflow/scripts/cafe5_go_enrichment.py \
    results/orthology/cafe5/Base_change.tab \
    results/orthology/cafe5/Base_family_results_FDR.tsv \
    "$OF/Orthogroups/Orthogroups.tsv" \
    "$ANNOT_DIR/04.function/GO.result.xls" \
    "$ANNOT_DIR/04.function/InterPro.result.xls" \
    results/orthology/enrichment \
    Halodule_wrightii
