# Halodule wrightii genome: QUAST of the assembly and comparative synteny (JCVI).
# The remaining analyses are standalone scripts in scripts/ (see README.md).
#
# Run from the repository root after scripts/00_setup.sh, with HALODULE_DELIVERY
# set to the sequencing-provider delivery directory:
#     snakemake --profile profiles/slurm

import os

configfile: "config/config.yaml"

DELIVERY = os.environ.get("HALODULE_DELIVERY")
if not DELIVERY or not os.path.isdir(DELIVERY):
    raise WorkflowError("Set HALODULE_DELIVERY to the sequencing-provider delivery directory.")

ANNOTATION_DIR = os.path.join(DELIVERY, "result/annotation_result/02.gene")

include: "workflow/rules/quast.smk"
include: "workflow/rules/comparative.smk"


rule all:
    input:
        "results/genome_qc/quast",
        "results/comparative/COMPARATIVE_COMPLETE",
