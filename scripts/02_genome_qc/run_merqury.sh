#!/bin/bash
# Merqury-style QV and k-mer completeness of the cleaned assembly against
# k=21 k-mers from the Illumina WGS reads.
#
# The solid-k-mer cutoff is taken from the read k-mer histogram with Merqury's
# kmerHistToPloidyDepth utility (as in Merqury's spectra-cn.sh). QV and
# completeness then follow the Merqury formulas:
#   QV           = -10 log10(1 - (1 - asm_only/total)^(1/k)), using k-mer occurrences
#   completeness = 100 * (solid read k-mers in assembly) / (solid read k-mers), distinct k-mers
# reads.hist is also the GenomeScope2 input (run_genomescope2.sh).
# Environment: workflow/envs/merqury.yaml
#SBATCH --job-name=merqury
#SBATCH --partition=longq7
#SBATCH --cpus-per-task=32
#SBATCH --mem=128000
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
source config/paths.sh

K=21
WD=results/genome_qc/merqury
mkdir -p "$WD"
ASM_FA=$(realpath "$CLEAN_ASSEMBLY")
R1=$(realpath "$ILLUMINA_R1"); R2=$(realpath "$ILLUMINA_R2")
cd "$WD"

meryl() { conda run -n merqury meryl "$@"; }
present_count()  { meryl statistics "$1" | awk '/^ *present/  {print $2}'; }
distinct_count() { meryl statistics "$1" | awk '/^ *distinct/ {print $2}'; }

# Read k-mer database and histogram
meryl k=$K count "$R1" "$R2" output reads.meryl
meryl histogram reads.meryl > reads.hist

# Solid-k-mer cutoff
MERQURY=$(conda run -n merqury bash -c 'echo $MERQURY')
conda run -n merqury java -jar -Xmx1g "$MERQURY/eval/kmerHistToPloidyDepth.jar" reads.hist > reads.hist.ploidy
FILT=$(sed -n 2p reads.hist.ploidy | awk '{print $NF}')
echo "$FILT" > reads.filt
meryl greater-than "$FILT" reads.meryl output reads.solid.meryl

# Assembly k-mers
asm=halodule.chromosome.cleaned
meryl k=$K count "$ASM_FA" output $asm.meryl

# QV: assembly k-mers absent from the reads
meryl difference $asm.meryl reads.meryl output $asm.0.meryl
ASM_ONLY=$(present_count $asm.0.meryl)
TOTAL=$(present_count $asm.meryl)
ERROR=$(echo "$ASM_ONLY $TOTAL" | awk -v k=$K '{print (1-(1-$1/$2)^(1/k))}')
QV=$(echo "$ASM_ONLY $TOTAL" | awk -v k=$K '{print (-10*log(1-(1-$1/$2)^(1/k))/log(10))}')
echo -e "$asm\t$ASM_ONLY\t$TOTAL\t$QV\t$ERROR" > $asm.qv

# k-mer completeness: solid read k-mers present in the assembly
meryl intersect $asm.meryl reads.solid.meryl output $asm.solid.meryl
TOTAL_SOLID=$(distinct_count reads.solid.meryl)
ASM_SOLID=$(distinct_count $asm.solid.meryl)
COMPLETENESS=$(echo "$ASM_SOLID $TOTAL_SOLID" | awk '{printf "%.4f", (100*$1/$2)}')
echo -e "$asm\tall\t$ASM_SOLID\t$TOTAL_SOLID\t$COMPLETENESS" > $asm.completeness.stats

cat $asm.qv $asm.completeness.stats
