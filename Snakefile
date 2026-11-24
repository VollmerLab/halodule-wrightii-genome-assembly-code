# Halodule wrightii genome analyses.
#
# Run from the repository root:
#     snakemake --profile profiles/slurm
# All input locations are set in config/config.yaml.

import os
import re

configfile: "config/config.yaml"

DATA_DIR = config["data_dir"]
if not os.path.isdir(DATA_DIR):
    raise WorkflowError(f"data_dir in config/config.yaml not found: {DATA_DIR}")
DATA_DIR = os.path.abspath(DATA_DIR)

D = config["data_files"]
ASSEMBLY_RAW = os.path.join(DATA_DIR, D["assembly"])
ANNOT_DIR = os.path.join(DATA_DIR, D["annotation"])
os.environ["HALODULE_ANNOTATION"] = ANNOT_DIR   # read by some scripts in workflow/scripts
GENE_DIR = os.path.join(ANNOT_DIR, "02.gene")
ILLUMINA_R1 = os.path.join(DATA_DIR, D["illumina_r1"])
ILLUMINA_R2 = os.path.join(DATA_DIR, D["illumina_r2"])
HIC_DIR = os.path.join(DATA_DIR, D["hic_dir"])

PART = config["partitions"]

# Assembly as used throughout (link to the provider assembly, whose directory
# name contains a space)
REF = "resources/reference/halodule.chromosome.fa"

# Assembly and annotation after removal of the contaminant contigs
CLEAN_DIR = "results/contamination"
CLEAN_ASSEMBLY = f"{CLEAN_DIR}/halodule.chromosome.cleaned.fa"
CLEAN_GFF = f"{CLEAN_DIR}/annotation/seagrass_seagrass.Genome.V1.gff3"
CLEAN_PEP = f"{CLEAN_DIR}/annotation/seagrass_seagrass.Genome.V1.pep"
CLEAN_PRIMARY_PEP = f"{CLEAN_DIR}/annotation/seagrass_seagrass.Genome.V1.primary_transcript.pep"

include: "workflow/rules/contamination.smk"
include: "workflow/rules/genome_qc.smk"
include: "workflow/rules/comparative.smk"
include: "workflow/rules/synteny_ks.smk"
include: "workflow/rules/orthology.smk"
include: "workflow/rules/hic.smk"
include: "workflow/rules/figures.smk"
include: "workflow/rules/genbank.smk"


rule all:
    input:
        rules.contamination_all.input,
        rules.genome_qc_all.input,
        rules.comparative_all.input,
        rules.synteny_ks_all.input,
        rules.orthology_all.input,
        rules.hic_all.input,
        rules.figures_all.input,
        rules.genbank_all.input,
