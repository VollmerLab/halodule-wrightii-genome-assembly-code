#!/bin/bash
# GenomeScope2 on the k=21 Illumina k-mer histogram from run_merqury.sh,
# fitting haploid to tetraploid models (p = 1-4).
# Environment: workflow/envs/genomescope2.yaml
set -euo pipefail

HIST=results/genome_qc/merqury/reads.hist
OUT=results/genome_qc/genomescope2

for P in 1 2 3 4; do
    conda run -n genomescope2 genomescope2 -i "$HIST" -o "$OUT/ploidy_p$P" \
        -k 21 -p "$P" -n "halodule_p$P"
done
