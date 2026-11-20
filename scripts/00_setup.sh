#!/bin/bash
# Link the provider assembly into resources/reference/ and create the log
# directory used by the SLURM scripts. Run once from the repository root.
set -euo pipefail
source config/paths.sh

mkdir -p resources/reference logs
ln -sfn "$ASSEMBLY_RAW" "$REF"
samtools faidx "$REF"
echo "Reference: $REF -> $ASSEMBLY_RAW"
