# Input locations shared by the shell scripts in scripts/.
# All scripts are run from the repository root and source this file.
#
# Set HALODULE_DELIVERY to the directory holding the sequencing-provider
# delivery (contains Data/ and result/). Everything else is relative to it or
# to the repository root.

: "${HALODULE_DELIVERY:?Set HALODULE_DELIVERY to the sequencing-provider delivery directory}"

# Provider assembly and annotation
ASSEMBLY_RAW="$HALODULE_DELIVERY/result/assembly result/assembly_final.fasta"
ANNOT_DIR="$HALODULE_DELIVERY/result/annotation_result"
GENE_DIR="$ANNOT_DIR/02.gene"

# Raw reads
ILLUMINA_R1="$HALODULE_DELIVERY/Data/Illumina_WGS/1.rawdata/HSG_1A-HSG_1A/HSG_1A_1.fq.gz"
ILLUMINA_R2="$HALODULE_DELIVERY/Data/Illumina_WGS/1.rawdata/HSG_1A-HSG_1A/HSG_1A_2.fq.gz"
HIC_DIR="$HALODULE_DELIVERY/Data/hic_rawdata"

# Assembly as used throughout (symlink created by scripts/00_setup.sh; the
# provider directory name contains a space, which several tools do not accept)
REF=resources/reference/halodule.chromosome.fa

# Assembly and annotation after removal of the contaminant contigs (step 01)
CLEAN_DIR=results/contamination
CLEAN_ASSEMBLY=$CLEAN_DIR/halodule.chromosome.cleaned.fa
CLEAN_GFF=$CLEAN_DIR/annotation/seagrass_seagrass.Genome.V1.gff3
CLEAN_PEP=$CLEAN_DIR/annotation/seagrass_seagrass.Genome.V1.pep
CLEAN_PRIMARY_PEP=$CLEAN_DIR/annotation/seagrass_seagrass.Genome.V1.primary_transcript.pep

# NCBI FCS installation (fcs.py, run_fcsadaptor.sh and the .sif images in
# $FCS_DIR/bin, GX database in $FCS_DIR/gxdb)
FCS_DIR=${FCS_DIR:-tools/fcs}
