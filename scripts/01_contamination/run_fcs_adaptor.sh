#!/bin/bash
# FCS-adaptor: screen the assembly for adaptor and vector contamination.
#SBATCH --job-name=fcs_adaptor
#SBATCH --partition=shortq7
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=05:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
source config/paths.sh

OUT=$CLEAN_DIR/fcs_adaptor
mkdir -p "$OUT"

"$FCS_DIR/bin/run_fcsadaptor.sh" \
    --fasta-input "$REF" \
    --output-dir "$OUT" \
    --euk \
    --container-engine singularity \
    --image "$FCS_DIR/bin/fcs-adaptor.sif"
