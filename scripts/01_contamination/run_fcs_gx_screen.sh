#!/bin/bash
# FCS-GX: screen the assembly for foreign-organism contamination.
# The GX database is loaded into memory, so this needs ~500 GB RAM.
#SBATCH --job-name=fcs_gx_screen
#SBATCH --partition=longq7-vollmer
#SBATCH --cpus-per-task=48
#SBATCH --mem=480G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
source config/paths.sh

TAXID=13078   # Halodule wrightii
OUT=$CLEAN_DIR/fcs_gx
mkdir -p "$OUT"

python3 "$FCS_DIR/bin/fcs.py" --image "$FCS_DIR/bin/fcs-gx.sif" screen genome \
    --fasta "$REF" \
    --out-dir "$OUT" \
    --gx-db "$FCS_DIR/gxdb" \
    --tax-id "$TAXID"
