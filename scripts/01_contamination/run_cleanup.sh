#!/bin/bash
# Remove the FCS-GX EXCLUDE contigs (excluded_contigs.tsv) from the assembly
# and their genes from the annotation, then extract one protein per gene.
# Environment: workflow/envs/analysis.yaml
set -euo pipefail
source config/paths.sh

python3 scripts/01_contamination/remove_contaminant_contigs.py "$REF" "$CLEAN_ASSEMBLY"
samtools faidx "$CLEAN_ASSEMBLY"

python3 scripts/01_contamination/filter_contaminated_annotation.py "$GENE_DIR" "$CLEAN_DIR"

python3 workflow/scripts/primary_transcript_fasta.py "$CLEAN_PEP" "$CLEAN_PRIMARY_PEP"
