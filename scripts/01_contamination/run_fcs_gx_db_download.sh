#!/bin/bash
# Download and verify the FCS-GX "all" database (~500 GB).
#SBATCH --job-name=fcs_gx_db
#SBATCH --partition=longq7
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
source config/paths.sh

MANIFEST="https://ncbi-fcs-gx.s3.amazonaws.com/gxdb/latest/all.manifest"

python3 "$FCS_DIR/bin/fcs.py" --image "$FCS_DIR/bin/fcs-gx.sif" db get \
    --mft "$MANIFEST" --dir "$FCS_DIR/gxdb"
python3 "$FCS_DIR/bin/fcs.py" --image "$FCS_DIR/bin/fcs-gx.sif" db check \
    --mft "$MANIFEST" --dir "$FCS_DIR/gxdb"
