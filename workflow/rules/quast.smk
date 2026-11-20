rule quast:
    input:
        assembly=config["assembly"]["fasta"]
    output:
        directory("results/genome_qc/quast")
    threads: 8
    resources:
        mem_mb=16000,
        time="02:00:00"
    conda:
        "../envs/quast.yaml"
    shell:
        """
        quast.py {input.assembly} \
            --threads {threads} \
            --eukaryote \
            --large \
            -o {output}
        """
