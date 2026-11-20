#!/bin/bash
# Stage the OrthoFinder protein inputs.
#   results/orthology/orthofinder/proteins           final 5-species set: one protein
#                                                    per gene for H. wrightii (cleaned
#                                                    annotation) and the comparison species
#   results/orthology/orthofinder_6species/proteins  initial set including H. pinifolia,
#                                                    used to evaluate the H. pinifolia
#                                                    annotation (all H. wrightii isoforms)
# Comparison-species proteins are the JCVI protein files from the Snakemake workflow.
set -euo pipefail
source config/paths.sh

JCVI=results/comparative/jcvi
declare -A SCINAME=(
    [cymodocea_nodosa]=Cymodocea_nodosa
    [posidonia_oceanica]=Posidonia_oceanica
    [thalassia_testudinum]=Thalassia_testudinum
    [zostera_marina]=Zostera_marina
)

FINAL=results/orthology/orthofinder/proteins
SIX=results/orthology/orthofinder_6species/proteins
mkdir -p "$FINAL" "$SIX"

for SP in "${!SCINAME[@]}"; do
    cp "$JCVI/$SP.pep" "$FINAL/${SCINAME[$SP]}.fa"
    cp "$JCVI/$SP.pep" "$SIX/${SCINAME[$SP]}.fa"
done
cp "$CLEAN_PRIMARY_PEP" "$FINAL/Halodule_wrightii.fa"

cp "$JCVI/halo.pep" "$SIX/Halodule_wrightii.fa"
cp "$JCVI/halodule_pinifolia.pep" "$SIX/Halodule_pinifolia.fa"

grep -c '^>' "$FINAL"/*.fa "$SIX"/*.fa
