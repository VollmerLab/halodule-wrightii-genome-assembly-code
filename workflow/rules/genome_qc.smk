# Assembly statistics, QUAST, BUSCO, Merqury QV / k-mer completeness and
# GenomeScope2.

QC_DIR = "results/genome_qc"
LINEAGE = config["busco_lineage"]
K = config["kmer_size"]
BUSCO_COMPARATIVE = ["cymodocea_nodosa", "halodule_pinifolia", "posidonia_oceanica",
                     "thalassia_testudinum", "zostera_marina"]
QUAST_COMPARATIVE = [sp for sp, files in config["species"].items() if "genome" in files]


rule assembly_stats:
    """Sequence count, span, N50 and largest scaffold before and after cleanup."""
    input:
        fai = REF + ".fai",
        exclude = "config/excluded_contigs.tsv",
    output:
        f"{QC_DIR}/assembly_stats.tsv",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/assembly_stats.py {input.fai} {output}"


rule quast:
    input:
        assembly = CLEAN_ASSEMBLY,
    output:
        f"{QC_DIR}/quast/report.txt",
    params:
        outdir = f"{QC_DIR}/quast",
    threads: 8
    resources:
        mem_mb = 16000,
        time = "02:00:00",
    conda: "../envs/quast.yaml"
    shell:
        """
        quast.py {input.assembly} \
            --threads {threads} \
            --eukaryote \
            --large \
            -o {params.outdir}
        """


rule quast_comparative:
    input:
        config["genomes_dir"] + "/{species}.genome.fa",
    output:
        f"{QC_DIR}/quast_comparative/{{species}}/report.txt",
    params:
        outdir = f"{QC_DIR}/quast_comparative/{{species}}",
    threads: 16
    resources:
        partition = PART["long"],
        mem_mb = 32000,
        time = "12:00:00",
    conda: "../envs/quast.yaml"
    shell:
        "quast.py {input} -o {params.outdir} --threads {threads} --min-contig 0"


def busco_input(wc):
    if wc.name == "Halodule_wrightii":
        return CLEAN_PRIMARY_PEP
    return f"{GENOMES_DIR}/{wc.name}.pep.fa"


rule busco:
    """BUSCO in protein mode: one protein per gene for H. wrightii, and the
    protein sets of the comparison species."""
    input:
        busco_input,
    output:
        f"{QC_DIR}/busco/{{name}}/short_summary.specific.{LINEAGE}.{{name}}.txt",
    params:
        outpath = f"{QC_DIR}/busco",
        lineage = LINEAGE,
    threads: 32
    resources:
        mem_mb = 64000,
        time = "12:00:00",
    conda: "../envs/busco.yaml"
    shell:
        """
        busco -i {input} -m proteins -l {params.lineage} \
            -o {wildcards.name} --out_path {params.outpath} \
            --download_path resources/busco_downloads --cpu {threads} -f
        """


rule merqury:
    """QV and k-mer completeness of the cleaned assembly against k-mers from the
    Illumina WGS reads; also writes the read k-mer histogram."""
    input:
        asm = CLEAN_ASSEMBLY,
        r1 = ILLUMINA_R1,
        r2 = ILLUMINA_R2,
    output:
        hist = f"{QC_DIR}/merqury/reads.hist",
        qv = f"{QC_DIR}/merqury/halodule.chromosome.cleaned.qv",
        completeness = f"{QC_DIR}/merqury/halodule.chromosome.cleaned.completeness.stats",
    params:
        wd = f"{QC_DIR}/merqury",
        k = K,
    threads: 32
    resources:
        partition = PART["long"],
        mem_mb = 128000,
        time = "24:00:00",
    conda: "../envs/merqury.yaml"
    shell:
        """
        bash workflow/scripts/merqury_qv_completeness.sh {params.k} {input.asm} \
            {input.r1:q} {input.r2:q} {params.wd} {threads}
        """


rule genomescope2:
    """Genome size and heterozygosity from the k-mer histogram, ploidy 1-4."""
    input:
        f"{QC_DIR}/merqury/reads.hist",
    output:
        f"{QC_DIR}/genomescope2/ploidy_p{{p}}/halodule_p{{p}}_summary.txt",
    params:
        outdir = f"{QC_DIR}/genomescope2/ploidy_p{{p}}",
        k = K,
    conda: "../envs/genomescope2.yaml"
    shell:
        "genomescope2 -i {input} -o {params.outdir} -k {params.k} -p {wildcards.p} -n halodule_p{wildcards.p}"


rule genome_qc_all:
    input:
        f"{QC_DIR}/assembly_stats.tsv",
        f"{QC_DIR}/quast/report.txt",
        expand(f"{QC_DIR}/quast_comparative/{{species}}/report.txt", species=QUAST_COMPARATIVE),
        expand(f"{QC_DIR}/busco/{{name}}/short_summary.specific.{LINEAGE}.{{name}}.txt",
               name=["Halodule_wrightii"] + BUSCO_COMPARATIVE),
        f"{QC_DIR}/merqury/halodule.chromosome.cleaned.qv",
        f"{QC_DIR}/merqury/halodule.chromosome.cleaned.completeness.stats",
        expand(f"{QC_DIR}/genomescope2/ploidy_p{{p}}/halodule_p{{p}}_summary.txt", p=[1, 2, 3, 4]),
