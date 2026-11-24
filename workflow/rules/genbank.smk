# GenBank submission files: submission FASTA (the cleaned assembly), table2asn-ready
# GFF3, chromosome assignment table and the .sqn file. The .sqn step runs only
# when genbank.template is set in config/config.yaml.

GB_DIR = "results/genbank"
GB_TEMPLATE = config["genbank"]["template"]
TABLE2ASN = config["genbank"]["table2asn"]


rule genbank_fasta:
    input:
        CLEAN_ASSEMBLY,
    output:
        f"{GB_DIR}/submission.fsa",
    shell:
        "cp {input} {output}"


rule genbank_gff:
    input:
        gff = CLEAN_GFF,
        fun_ann = f"{ANNOT_DIR}/04.function/all_fun_ann.xls",
        trna = f"{ANNOT_DIR}/03.ncRNA/tRNA.gff",
        rrna = f"{ANNOT_DIR}/03.ncRNA/rRNA.gff",
        snrna = f"{ANNOT_DIR}/03.ncRNA/snRNA.gff",
        mirna = f"{ANNOT_DIR}/03.ncRNA/miRNA.gff",
        fai = REF + ".fai",
    output:
        f"{GB_DIR}/submission.gff3",
    log:
        "results/logs/genbank/build_submission_gff.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/build_submission_gff.py > {log} 2>&1"


rule genbank_chromosome_list:
    input:
        REF + ".fai",
    output:
        f"{GB_DIR}/chromosome_list.tsv",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/make_chromosome_list.py"


rule genbank_sqn:
    input:
        fsa = f"{GB_DIR}/submission.fsa",
        gff = f"{GB_DIR}/submission.gff3",
        template = GB_TEMPLATE or "config/template.sbt",
    output:
        f"{GB_DIR}/submission.sqn",
    params:
        template = lambda wc, input: os.path.abspath(input.template),
    resources:
        mem_mb = 32000,
        time = "05:00:00",
    shell:
        """
        cd {GB_DIR}
        {TABLE2ASN} -i submission.fsa -f submission.gff3 -t {params.template} \
            -j "[organism=Halodule wrightii]" \
            -T -euk -J -c w -Z -V v -huge \
            -o submission.sqn
        """


rule genbank_all:
    input:
        f"{GB_DIR}/submission.gff3",
        f"{GB_DIR}/chromosome_list.tsv",
        f"{GB_DIR}/submission.sqn" if GB_TEMPLATE else f"{GB_DIR}/submission.fsa",
