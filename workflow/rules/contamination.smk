# Reference link, NCBI FCS adaptor and contamination screening, and removal of
# the contaminant contigs (config/excluded_contigs.tsv: the FCS-GX EXCLUDE calls)
# and the genes on them.

FCS_DIR = config["fcs"]["dir"]
FCS_GXDB = config["fcs"]["gxdb"]


rule reference:
    """Link the provider assembly to resources/reference and index it."""
    input:
        ASSEMBLY_RAW,
    output:
        fa = REF,
        fai = REF + ".fai",
    conda: "../envs/analysis.yaml"
    shell:
        """
        ln -sfn {input:q} {output.fa}
        samtools faidx {output.fa}
        """


rule fcs_adaptor:
    """FCS-adaptor: adaptor and vector contamination."""
    input:
        fa = REF,
    output:
        directory(f"{CLEAN_DIR}/fcs_adaptor"),
    threads: 8
    resources:
        mem_mb = 32000,
        time = "05:00:00",
    shell:
        """
        mkdir -p {output}
        {FCS_DIR}/bin/run_fcsadaptor.sh \
            --fasta-input {input.fa} \
            --output-dir {output} \
            --euk \
            --container-engine singularity \
            --image {FCS_DIR}/bin/fcs-adaptor.sif
        """


rule fcs_gx_db:
    """Download (if not already present) and verify the FCS-GX "all" database (~500 GB)."""
    output:
        touch(f"{CLEAN_DIR}/fcs_gx_db_check.done"),
    params:
        manifest = config["fcs"]["gxdb_manifest"],
    threads: 4
    resources:
        partition = PART["long"],
        mem_mb = 16000,
        time = "48:00:00",
    shell:
        """
        if [ ! -s {FCS_GXDB}/all.gxi ]; then
            python3 {FCS_DIR}/bin/fcs.py --image {FCS_DIR}/bin/fcs-gx.sif db get \
                --mft {params.manifest} --dir {FCS_GXDB}
        fi
        python3 {FCS_DIR}/bin/fcs.py --image {FCS_DIR}/bin/fcs-gx.sif db check \
            --mft {params.manifest} --dir {FCS_GXDB}
        """


rule fcs_gx_screen:
    """FCS-GX: foreign-organism contamination. Loads the database into memory."""
    input:
        fa = REF,
        db = f"{CLEAN_DIR}/fcs_gx_db_check.done",
    output:
        directory(f"{CLEAN_DIR}/fcs_gx"),
    params:
        taxid = config["fcs"]["taxid"],
    threads: 48
    resources:
        partition = PART["highmem"],
        mem_mb = 480000,
        time = "12:00:00",
    shell:
        """
        mkdir -p {output}
        python3 {FCS_DIR}/bin/fcs.py --image {FCS_DIR}/bin/fcs-gx.sif screen genome \
            --fasta {input.fa} \
            --out-dir {output} \
            --gx-db {FCS_GXDB} \
            --tax-id {params.taxid}
        """


rule remove_contaminant_contigs:
    input:
        fa = REF,
        exclude = "config/excluded_contigs.tsv",
    output:
        fa = CLEAN_ASSEMBLY,
        fai = CLEAN_ASSEMBLY + ".fai",
    conda: "../envs/analysis.yaml"
    shell:
        """
        python3 workflow/scripts/remove_contaminant_contigs.py {input.fa} {output.fa}
        samtools faidx {output.fa}
        """


rule filter_contaminated_annotation:
    """Remove the genes on the contaminant contigs from the provider annotation."""
    input:
        gff = f"{GENE_DIR}/seagrass_seagrass.Genome.V1.gff3",
        pep = f"{GENE_DIR}/seagrass_seagrass.Genome.V1.pep",
        exclude = "config/excluded_contigs.tsv",
    output:
        gff = CLEAN_GFF,
        pep = CLEAN_PEP,
        log = f"{CLEAN_DIR}/excluded_genes.tsv",
    params:
        gene_dir = GENE_DIR,
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/filter_contaminated_annotation.py {params.gene_dir:q} {CLEAN_DIR}"


rule primary_transcripts:
    """One protein (the longest isoform) per gene."""
    input:
        CLEAN_PEP,
    output:
        CLEAN_PRIMARY_PEP,
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/primary_transcript_fasta.py {input} {output}"


rule contamination_all:
    input:
        CLEAN_ASSEMBLY + ".fai",
        CLEAN_PRIMARY_PEP,
        f"{CLEAN_DIR}/excluded_genes.tsv",
        [f"{CLEAN_DIR}/fcs_adaptor", f"{CLEAN_DIR}/fcs_gx"] if config["fcs"]["run"] else [],
