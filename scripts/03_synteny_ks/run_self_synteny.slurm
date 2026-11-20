#!/bin/bash
# Self-synteny: H. wrightii against itself with JCVI (default block settings),
# plus a --minspan 30 screen written to halo.halo2.anchors.simple.
# Requires results/comparative/jcvi/halo.{bed,pep} from the Snakemake workflow.
# Environment: workflow/envs/jcvi.yaml
#SBATCH --job-name=self_synteny
#SBATCH --partition=shortq7
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=05:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
cd results/comparative/jcvi

# JCVI needs distinct query and subject basenames
cp halo.bed halo2.bed
cp halo.pep halo2.pep

conda run -n jcvi python -m jcvi.compara.catalog ortholog halo halo2 \
    --dbtype=prot --no_strip_names --cpu="${SLURM_CPUS_PER_TASK:-16}"
conda run -n jcvi python -m jcvi.compara.synteny screen --minspan=30 --simple \
    halo.halo2.anchors halo.halo2.anchors.new

echo "Anchor pairs: $(grep -vc '^#' halo.halo2.anchors)"
