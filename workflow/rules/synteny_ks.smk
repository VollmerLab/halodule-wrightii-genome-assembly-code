# Self-synteny of H. wrightii (JCVI default block settings, plus a --minspan 30
# screen written to halo.halo2.anchors.simple), and Ks (Yang-Nielsen, PAML
# yn00; MUSCLE alignments) for the self-synteny pairs and for the syntenic
# H. wrightii-C. nodosa ortholog pairs.

JCVI_DIR = COMP_DIR + "/jcvi"


rule self_synteny:
    input:
        bed = JCVI_DIR + "/halo.bed",
        pep = JCVI_DIR + "/halo.pep",
    output:
        anchors = JCVI_DIR + "/halo.halo2.anchors",
        screened = JCVI_DIR + "/halo.halo2.anchors.simple",
    params:
        wdir = JCVI_DIR,
    threads: 16
    resources:
        mem_mb = 32000,
        time = "05:30:00",
    conda: "../envs/jcvi.yaml"
    shell:
        """
        cd {params.wdir}
        # JCVI needs distinct query and subject basenames
        cp halo.bed halo2.bed
        cp halo.pep halo2.pep
        python -m jcvi.compara.catalog ortholog halo halo2 \
            --dbtype=prot --no_strip_names --cpu={threads}
        python -m jcvi.compara.synteny screen --minspan=30 --simple \
            halo.halo2.anchors halo.halo2.anchors.new
        rm -f halo.halo2.anchors.new
        """


rule halo_cds:
    """H. wrightii CDS (provider annotation) for the Ks calculations."""
    input:
        f"{GENE_DIR}/seagrass_seagrass.Genome.V1.cds",
    output:
        JCVI_DIR + "/halo.cds",
    shell:
        "cp {input:q} {output}"


rule self_synteny_ks:
    input:
        anchors = JCVI_DIR + "/halo.halo2.anchors",
        cds = JCVI_DIR + "/halo.cds",
        pep = JCVI_DIR + "/halo.pep",
    output:
        JCVI_DIR + "/halo.halo2.ks",
    params:
        wdir = JCVI_DIR,
    threads: 16
    resources:
        partition = PART["long"],
        mem_mb = 16000,
        time = "24:00:00",
    conda: "../envs/jcvi_ks.yaml"
    shell:
        """
        cd {params.wdir}
        # Two-column pairs file from the anchors (block separators removed)
        grep -v '^#' halo.halo2.anchors | awk '{{print $1"\\t"$2}}' > halo.halo2.pairs
        python -m jcvi.compara.ks prepare halo.halo2.pairs halo.cds halo.pep \
            -o halo.halo2.paired.cds.fasta
        python -m jcvi.compara.ks calc halo.halo2.paired.cds.fasta \
            -o halo.halo2.ks --msa muscle
        """


rule interspecies_ks:
    input:
        anchors = JCVI_DIR + "/halo.cymodocea_nodosa.anchors",
        cds1 = JCVI_DIR + "/halo.cds",
        pep1 = JCVI_DIR + "/halo.pep",
        cds2 = GENOMES_DIR + "/cymodocea_nodosa.cds.fa",
        pep2 = JCVI_DIR + "/cymodocea_nodosa.pep",
    output:
        JCVI_DIR + "/halo_cymo.ks",
    params:
        wdir = JCVI_DIR,
        cds2 = lambda wc, input: os.path.abspath(input.cds2),
    threads: 16
    resources:
        partition = PART["long"],
        mem_mb = 16000,
        time = "24:00:00",
    conda: "../envs/jcvi_ks.yaml"
    shell:
        """
        cd {params.wdir}
        cat halo.cds {params.cds2:q} > halo_cymo.cds
        cat halo.pep cymodocea_nodosa.pep > halo_cymo.pep
        grep -v '^#' halo.cymodocea_nodosa.anchors | awk 'NF>=2{{print $1"\\t"$2}}' > halo_cymo.pairs
        python -m jcvi.compara.ks prepare halo_cymo.pairs halo_cymo.cds halo_cymo.pep \
            -o halo_cymo.paired.cds.fasta
        python -m jcvi.compara.ks calc halo_cymo.paired.cds.fasta \
            -o halo_cymo.ks --msa muscle
        """


rule synteny_ks_all:
    input:
        JCVI_DIR + "/halo.halo2.anchors.simple",
        JCVI_DIR + "/halo.halo2.ks",
        JCVI_DIR + "/halo_cymo.ks",
