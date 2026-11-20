#!/bin/bash
# Ks (Yang-Nielsen, PAML yn00; MUSCLE alignments) for all self-synteny anchor pairs.
# Environment: workflow/envs/jcvi_ks.yaml
#SBATCH --job-name=self_ks
#SBATCH --partition=longq7
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
source config/paths.sh
cp "$GENE_DIR/seagrass_seagrass.Genome.V1.cds" results/comparative/jcvi/halo.cds
cd results/comparative/jcvi

# Two-column pairs file from the anchors (block separators removed)
grep -v '^#' halo.halo2.anchors | awk '{print $1"\t"$2}' > halo.halo2.pairs

conda run -n jcvi_ks python -m jcvi.compara.ks prepare halo.halo2.pairs halo.cds halo.pep \
    -o halo.halo2.paired.cds.fasta
conda run -n jcvi_ks python -m jcvi.compara.ks calc halo.halo2.paired.cds.fasta \
    -o halo.halo2.ks --msa muscle
