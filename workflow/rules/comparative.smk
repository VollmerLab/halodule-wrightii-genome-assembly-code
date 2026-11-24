# Comparative synteny with JCVI (MCScan): H. wrightii against each comparison
# species, pairwise dot plots, and the H. wrightii-C. nodosa macrosynteny plot.
#
# Annotations of C. nodosa, P. oceanica, T. testudinum and H. pinifolia are the
# PSB Ghent Seagrass Database files set under psb: in config/config.yaml.
# H. pinifolia was included to evaluate its annotation and was excluded from the
# final comparative dataset.

COMP_DIR = "results/comparative"
# Synteny uses the provider annotation (all isoforms)
HALODULE_GFF = f"{GENE_DIR}/seagrass_seagrass.Genome.V1.gff3"
HALODULE_PEP = f"{GENE_DIR}/seagrass_seagrass.Genome.V1.pep"

NCBI_GENOMES = config["comparative"]["ncbi_genomes"]

# GFF feature/key used to build the JCVI BED for each annotation source
JCVI_GFF_ARGS = {
    "cymodocea_nodosa":     "--feature mRNA --key ID",
    "zostera_marina":       "--feature CDS --key Name --dedup",
    "posidonia_oceanica":   "--feature mRNA --key ID",
    "thalassia_testudinum": "--feature mRNA --key ID",
    "halodule_pinifolia":   "--feature gene --key ID",
}
SYNTENY_SPECIES = list(JCVI_GFF_ARGS)

wildcard_constraints:
    species = "|".join(SYNTENY_SPECIES),


rule download_ncbi_genome:
    """Download a genome assembly (and, where available, its annotation) from NCBI."""
    output:
        zip    = COMP_DIR + "/downloads/{species}.zip",
        genome = COMP_DIR + "/genomes/{species}.fa",
    params:
        acc     = lambda wc: NCBI_GENOMES[wc.species],
        workdir = COMP_DIR + "/downloads/{species}",
    resources:
        mem_mb = 8000,
        time   = "03:00:00",
    shell:
        """
        mkdir -p {params.workdir} results/comparative/genomes
        curl -L --retry 5 --retry-delay 30 --max-time 3600 \
            "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{params.acc}/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF&include_annotation_type=PROT_FASTA" \
            -o {output.zip}
        unzip -o {output.zip} -d {params.workdir}/
        find {params.workdir}/ncbi_dataset/data/{params.acc}/ -name "*.fna" | head -1 | \
            xargs -I{{}} cp {{}} {output.genome}
        """


rule psb_annotation:
    """Annotation (GFF3 and proteins) from the PSB Ghent Seagrass Database."""
    input:
        gff = lambda wc: config["psb"]["gff"][wc.species],
        pep = lambda wc: config["psb"]["proteins"][wc.species],
    output:
        gff = COMP_DIR + "/gff/{species}.gff3",
        pep = COMP_DIR + "/proteins/{species}.pep.fa",
    wildcard_constraints:
        species = "|".join(config["psb"]["gff"]),
    shell:
        """
        cp {input.gff} {output.gff}
        cp {input.pep} {output.pep}
        """


rule psb_cds:
    """C. nodosa CDS from the PSB Ghent Seagrass Database (for Ks)."""
    input:
        config["psb"]["cymodocea_nodosa_cds"],
    output:
        COMP_DIR + "/cds/Cymodocea_nodosa.cds.fa",
    shell:
        "cp {input} {output}"


rule ncbi_annotation:
    """Annotation (GFF3 and proteins) from the NCBI download (Z. marina)."""
    input:
        zip = COMP_DIR + "/downloads/{species}.zip",
    output:
        gff = COMP_DIR + "/gff/{species}.gff3",
        pep = COMP_DIR + "/proteins/{species}.pep.fa",
    params:
        acc     = lambda wc: NCBI_GENOMES[wc.species],
        workdir = COMP_DIR + "/downloads/{species}",
    wildcard_constraints:
        species = "|".join(config["comparative"]["ncbi_annotation"]),
    shell:
        """
        mkdir -p results/comparative/gff results/comparative/proteins
        cp {params.workdir}/ncbi_dataset/data/{params.acc}/genomic.gff {output.gff}
        cp {params.workdir}/ncbi_dataset/data/{params.acc}/protein.faa {output.pep}
        """


rule prep_halodule_jcvi:
    """H. wrightii annotation as JCVI BED and protein FASTA with short headers."""
    input:
        gff = HALODULE_GFF,
        pep = HALODULE_PEP,
    output:
        bed = COMP_DIR + "/jcvi/halo.bed",
        pep = COMP_DIR + "/jcvi/halo.pep",
    conda: "../envs/jcvi.yaml"
    resources:
        mem_mb = 8000,
        time   = "00:30:00",
    shell:
        """
        mkdir -p results/comparative/jcvi
        python workflow/scripts/prep_jcvi_gff.py {input.gff} {output.bed} \
            --feature mRNA --key ID
        awk '/^>/ {{print $1; next}} {{print}}' {input.pep} > {output.pep}
        """


rule prep_comparative_jcvi:
    """Comparison-species annotation as JCVI BED and protein FASTA with short headers."""
    input:
        gff = COMP_DIR + "/gff/{species}.gff3",
        pep = COMP_DIR + "/proteins/{species}.pep.fa",
    output:
        bed = COMP_DIR + "/jcvi/{species}.bed",
        pep = COMP_DIR + "/jcvi/{species}.pep",
    conda: "../envs/jcvi.yaml"
    params:
        gff_args = lambda wc: JCVI_GFF_ARGS[wc.species],
    resources:
        mem_mb = 8000,
        time   = "00:30:00",
    shell:
        """
        mkdir -p results/comparative/jcvi
        python workflow/scripts/prep_jcvi_gff.py {input.gff} {output.bed} {params.gff_args}
        awk '/^>/ {{print $1; next}} {{print}}' {input.pep} > {output.pep}
        """


rule jcvi_synteny:
    """LAST alignment and collinear-block detection (JCVI defaults), followed by
    a --minspan 30 screen written to halo.{species}.anchors.simple."""
    input:
        bed1 = COMP_DIR + "/jcvi/halo.bed",
        pep1 = COMP_DIR + "/jcvi/halo.pep",
        bed2 = COMP_DIR + "/jcvi/{species}.bed",
        pep2 = COMP_DIR + "/jcvi/{species}.pep",
    output:
        anchors = COMP_DIR + "/jcvi/halo.{species}.anchors",
        screened = COMP_DIR + "/jcvi/halo.{species}.anchors.simple",
    conda: "../envs/jcvi.yaml"
    params:
        wdir = COMP_DIR + "/jcvi",
    threads: 16
    resources:
        partition = PART["long"],
        mem_mb    = 32000,
        time      = "48:00:00",
    shell:
        """
        cd {params.wdir}
        python -m jcvi.compara.catalog ortholog halo {wildcards.species} \
            --dbtype=prot --no_strip_names --cpu={threads}
        python -m jcvi.compara.synteny screen --minspan=30 --simple \
            halo.{wildcards.species}.anchors halo.{wildcards.species}.anchors.new
        rm -f halo.{wildcards.species}.anchors.new
        """


rule jcvi_dotplot:
    """Pairwise dot plot from the JCVI anchors."""
    input:
        anchors = COMP_DIR + "/jcvi/halo.{species}.anchors",
        bed1    = COMP_DIR + "/jcvi/halo.bed",
        bed2    = COMP_DIR + "/jcvi/{species}.bed",
    output:
        pdf = COMP_DIR + "/figures/dotplot_halo_{species}.pdf",
    conda: "../envs/jcvi.yaml"
    params:
        wdir = COMP_DIR + "/jcvi",
    resources:
        mem_mb = 16000,
        time   = "01:00:00",
    shell:
        """
        mkdir -p results/comparative/figures
        cd {params.wdir}
        python -m jcvi.graphics.dotplot halo.{wildcards.species}.anchors \
            --qbed halo.bed --sbed {wildcards.species}.bed --format=pdf
        cp halo.{wildcards.species}.pdf ../../../{output.pdf}
        """


rule jcvi_macrosynteny:
    """Macrosynteny plot: H. wrightii chromosome-scale superscaffolds vs C. nodosa."""
    input:
        anchors = COMP_DIR + "/jcvi/halo.cymodocea_nodosa.anchors",
        bed1    = COMP_DIR + "/jcvi/halo.bed",
        bed2    = COMP_DIR + "/jcvi/cymodocea_nodosa.bed",
    output:
        seqids = COMP_DIR + "/jcvi/seqids",
        layout = COMP_DIR + "/jcvi/layout",
        pdf    = COMP_DIR + "/figures/macrosynteny_halo_cymo.pdf",
    conda: "../envs/jcvi.yaml"
    params:
        wdir = COMP_DIR + "/jcvi",
    resources:
        mem_mb = 16000,
        time   = "01:00:00",
    shell:
        """
        mkdir -p results/comparative/figures
        cd {params.wdir}
        python -c "
import collections

# H. wrightii: superscaffolds in numeric order
h_counts = collections.Counter(line.split()[0] for line in open('halo.bed') if line.strip())
h = sorted([c for c in h_counts if c.startswith('Superscaffold')],
           key=lambda x: int(x.replace('Superscaffold', '')))

# C. nodosa: scaffolds with >= 20 genes
c_counts = collections.Counter(line.split()[0] for line in open('cymodocea_nodosa.bed') if line.strip())
c = [s for s, n in c_counts.most_common(30) if n >= 20]

with open('seqids', 'w') as f:
    f.write(','.join(h) + '\\n')
    f.write(','.join(c) + '\\n')
"
        python -m jcvi.compara.synteny simple halo.cymodocea_nodosa.anchors \
            --qbed=halo.bed --sbed=cymodocea_nodosa.bed
        cat > layout << 'LAYOUT'
# y, xstart, xend, rotation, color, label, va, bed
0.7, 0.05, 0.95, 0, m, H. wrightii, top, halo.bed
0.3, 0.05, 0.95, 0, g, C. nodosa, bottom, cymodocea_nodosa.bed
# edges
e, 0, 1, halo.cymodocea_nodosa.simple
LAYOUT
        python -m jcvi.graphics.karyotype seqids layout --format=pdf
        cp karyotype.pdf ../../../{output.pdf}
        """


rule comparative_all:
    input:
        expand(COMP_DIR + "/figures/dotplot_halo_{species}.pdf", species=SYNTENY_SPECIES),
        expand(COMP_DIR + "/jcvi/halo.{species}.anchors.simple", species=SYNTENY_SPECIES),
        COMP_DIR + "/figures/macrosynteny_halo_cymo.pdf",
