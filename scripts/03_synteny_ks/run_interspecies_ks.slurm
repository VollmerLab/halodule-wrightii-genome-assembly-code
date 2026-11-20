#!/bin/bash
# Ks for syntenic H. wrightii-C. nodosa ortholog pairs (anchors from the
# Snakemake jcvi_synteny rule). Used with the TimeTree split (35 Mya) to
# date the self-synteny Ks peak (scripts/06_figures/plot_ks_wgd_vs_speciation_paper.py).
# Requires results/comparative/cds/Cymodocea_nodosa.cds.fa (PSB Ghent C. nodosa CDS).
# Environment: workflow/envs/jcvi_ks.yaml
#SBATCH --job-name=interks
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

cat halo.cds ../cds/Cymodocea_nodosa.cds.fa > halo_cymo.cds
cat halo.pep cymodocea_nodosa.pep > halo_cymo.pep
grep -v '^#' halo.cymodocea_nodosa.anchors | awk 'NF>=2{print $1"\t"$2}' > halo_cymo.pairs

conda run -n jcvi_ks python -m jcvi.compara.ks prepare halo_cymo.pairs halo_cymo.cds halo_cymo.pep \
    -o halo_cymo.paired.cds.fasta
conda run -n jcvi_ks python -m jcvi.compara.ks calc halo_cymo.paired.cds.fasta \
    -o halo_cymo.ks --msa muscle
