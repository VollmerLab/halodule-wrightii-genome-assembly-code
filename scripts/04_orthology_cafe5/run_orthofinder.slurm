#!/bin/bash
# OrthoFinder (MSA mode: MUSCLE alignments, FastTree gene trees).
# Usage:
#   sbatch scripts/04_orthology_cafe5/run_orthofinder.slurm                         # final 5-species run
#   sbatch scripts/04_orthology_cafe5/run_orthofinder.slurm orthofinder_6species    # H. pinifolia evaluation
# Environment: workflow/envs/orthofinder.yaml
#SBATCH --job-name=orthofinder
#SBATCH --partition=longq7-vollmer
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

RUN=${1:-orthofinder}
DIR=results/orthology/$RUN

conda run -n orthofinder orthofinder -f "$DIR/proteins" \
    -t "${SLURM_CPUS_PER_TASK:-32}" -o "$DIR/results" \
    -M msa -A muscle -T fasttree
