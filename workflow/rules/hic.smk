# Hi-C contact map: BWA-MEM (-5SP) per library, pairtools parse/sort/merge/dedup/select,
# 1 Mb cooler matrix, ICE balancing and a multiresolution .mcool (1, 2, 4, 8 Mb).

HIC_OUT = "results/hic"
HIC_LANES = [1, 2]


rule hic_index:
    input:
        REF,
    output:
        multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa"),
    resources:
        mem_mb = 16000,
        time = "05:00:00",
    conda: "../envs/hic.yaml"
    shell:
        "bwa index {input}"


rule hic_align:
    input:
        ref = REF,
        idx = multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa"),
        r1 = f"{HIC_DIR}/Halodule-wrightii-{{lane}}_1.fq.gz",
        r2 = f"{HIC_DIR}/Halodule-wrightii-{{lane}}_2.fq.gz",
    output:
        f"{HIC_OUT}/lane{{lane}}.bam",
    threads: 16
    resources:
        partition = PART["long"],
        mem_mb = 64000,
        time = "24:00:00",
    conda: "../envs/hic.yaml"
    shell:
        """
        bwa mem -5SP -t {threads} {input.ref} {input.r1:q} {input.r2:q} \
            | samtools view -bS -@ 4 - > {output}
        """


rule hic_parse_sort:
    input:
        bam = f"{HIC_OUT}/lane{{lane}}.bam",
        fai = REF + ".fai",
    output:
        f"{HIC_OUT}/lane{{lane}}.sorted.pairs.gz",
    params:
        tmp = f"{HIC_OUT}/tmp",
    threads: 16
    resources:
        partition = PART["long"],
        mem_mb = 64000,
        time = "24:00:00",
    conda: "../envs/hic.yaml"
    shell:
        """
        mkdir -p {params.tmp}
        pairtools parse \
            --min-mapq 30 \
            --walks-policy 5unique \
            --max-inter-align-gap 30 \
            -c {input.fai} \
            --nproc-in {threads} --nproc-out 4 \
            {input.bam} \
        | pairtools sort --nproc {threads} --tmpdir {params.tmp} -o {output}
        """


rule hic_merge_dedup:
    input:
        expand(f"{HIC_OUT}/lane{{lane}}.sorted.pairs.gz", lane=HIC_LANES),
    output:
        pairs = f"{HIC_OUT}/all.dedup.pairs.gz",
        stats = f"{HIC_OUT}/dedup_stats.txt",
    threads: 16
    resources:
        partition = PART["long"],
        mem_mb = 64000,
        time = "24:00:00",
    conda: "../envs/hic.yaml"
    shell:
        """
        pairtools merge {input} --nproc {threads} \
        | pairtools dedup \
            --output {output.pairs} \
            --output-stats {output.stats} \
            --nproc-in {threads} --nproc-out 4
        """


rule hic_select_valid:
    """Keep uniquely mapped and rescued pairs."""
    input:
        f"{HIC_OUT}/all.dedup.pairs.gz",
    output:
        f"{HIC_OUT}/all.valid.pairs.gz",
    threads: 8
    resources:
        mem_mb = 16000,
    conda: "../envs/hic.yaml"
    shell:
        """
        pairtools select '(pair_type == "UU") or (pair_type == "UR") or (pair_type == "RU")' \
            --nproc-in 4 --nproc-out 4 \
            -o {output} {input}
        """


rule hic_cooler:
    """1 Mb contact matrix with ICE balancing."""
    input:
        pairs = f"{HIC_OUT}/all.valid.pairs.gz",
        fai = REF + ".fai",
    output:
        sizes = f"{HIC_OUT}/genome.sizes",
        cool = f"{HIC_OUT}/all.1mb.cool",
    threads: 16
    resources:
        mem_mb = 64000,
    conda: "../envs/hic.yaml"
    shell:
        """
        cut -f1,2 {input.fai} > {output.sizes}
        cooler cload pairs --chunksize 10000000 -c1 2 -p1 3 -c2 4 -p2 5 \
            {output.sizes}:1000000 {input.pairs} {output.cool}
        cooler balance --nproc {threads} {output.cool}
        """


rule hic_zoomify:
    input:
        f"{HIC_OUT}/all.1mb.cool",
    output:
        f"{HIC_OUT}/all.mcool",
    threads: 16
    resources:
        mem_mb = 32000,
    conda: "../envs/hic.yaml"
    shell:
        """
        cooler zoomify --nproc {threads} --resolutions 1000000,2000000,4000000,8000000 \
            -o {output} {input}
        """


rule hic_all:
    input:
        f"{HIC_OUT}/all.mcool",
