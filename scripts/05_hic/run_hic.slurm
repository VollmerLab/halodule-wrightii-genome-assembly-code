#!/bin/bash
# Hi-C contact map: BWA-MEM (-5SP) per library, pairtools parse/sort/merge/dedup/select,
# 1 Mb cooler matrix, ICE balancing, multiresolution .mcool (1, 2, 4, 8 Mb).
# Environment: workflow/envs/hic.yaml
#SBATCH --job-name=hic
#SBATCH --partition=longq7
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
source config/paths.sh
eval "$(conda shell.bash hook)"
conda activate hic

THREADS=${SLURM_CPUS_PER_TASK:-16}
OUT=results/hic
mkdir -p "$OUT/tmp"

# 1. Index reference
[ -f "$REF.bwt" ] || bwa index "$REF"
[ -f "$REF.fai" ] || samtools faidx "$REF"

# 2. Align each library
for LANE in 1 2; do
    bwa mem -5SP -t "$THREADS" "$REF" \
        "$HIC_DIR/Halodule-wrightii-${LANE}_1.fq.gz" "$HIC_DIR/Halodule-wrightii-${LANE}_2.fq.gz" \
        | samtools view -bS -@ 4 - > "$OUT/lane${LANE}.bam"
done

# 3. Parse and sort each library to pairs
for LANE in 1 2; do
    pairtools parse \
        --min-mapq 30 \
        --walks-policy 5unique \
        --max-inter-align-gap 30 \
        -c "$REF.fai" \
        --nproc-in "$THREADS" --nproc-out 4 \
        "$OUT/lane${LANE}.bam" \
    | pairtools sort --nproc "$THREADS" --tmpdir "$OUT/tmp" -o "$OUT/lane${LANE}.sorted.pairs.gz"
done

# 4. Merge and remove duplicates
pairtools merge "$OUT/lane1.sorted.pairs.gz" "$OUT/lane2.sorted.pairs.gz" --nproc "$THREADS" \
| pairtools dedup \
    --output "$OUT/all.dedup.pairs.gz" \
    --output-stats "$OUT/dedup_stats.txt" \
    --nproc-in "$THREADS" --nproc-out 4

# 5. Keep uniquely mapped and rescued pairs
pairtools select '(pair_type == "UU") or (pair_type == "UR") or (pair_type == "RU")' \
    --nproc-in 4 --nproc-out 4 \
    -o "$OUT/all.valid.pairs.gz" "$OUT/all.dedup.pairs.gz"

# 6. 1 Mb contact matrix, balancing, multiresolution file
cut -f1,2 "$REF.fai" > "$OUT/genome.sizes"
cooler cload pairs --chunksize 10000000 -c1 2 -p1 3 -c2 4 -p2 5 \
    "$OUT/genome.sizes:1000000" "$OUT/all.valid.pairs.gz" "$OUT/all.1mb.cool"
cooler balance --nproc "$THREADS" "$OUT/all.1mb.cool"
cooler zoomify --nproc "$THREADS" --resolutions 1000000,2000000,4000000,8000000 \
    -o "$OUT/all.mcool" "$OUT/all.1mb.cool"
