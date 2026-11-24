# OrthoFinder (MSA mode: MUSCLE alignments, FastTree gene trees), CAFE5 gene
# family evolution and GO / InterPro / Pfam enrichment of the families expanded
# on the H. wrightii branch.
#
# Two OrthoFinder runs:
#   orthofinder           final 5-species set: one protein per gene for
#                         H. wrightii (cleaned annotation) and the comparison species
#   orthofinder_6species  initial set including H. pinifolia, used to evaluate the
#                         H. pinifolia annotation (all H. wrightii isoforms)
# Comparison-species proteins are the JCVI protein files (comparative.smk).

ORTHO_DIR = "results/orthology"
CAFE_DIR = f"{ORTHO_DIR}/cafe5"

SCINAME = {
    "cymodocea_nodosa": "Cymodocea_nodosa",
    "posidonia_oceanica": "Posidonia_oceanica",
    "thalassia_testudinum": "Thalassia_testudinum",
    "zostera_marina": "Zostera_marina",
}
ORTHO_RUNS = {
    "orthofinder": dict(
        {SCINAME[sp]: f"{JCVI_DIR}/{sp}.pep" for sp in SCINAME},
        Halodule_wrightii=CLEAN_PRIMARY_PEP,
    ),
    "orthofinder_6species": dict(
        {SCINAME[sp]: f"{JCVI_DIR}/{sp}.pep" for sp in SCINAME},
        Halodule_wrightii=f"{JCVI_DIR}/halo.pep",
        Halodule_pinifolia=f"{JCVI_DIR}/halodule_pinifolia.pep",
    ),
}


def of_results(run):
    return f"{ORTHO_DIR}/{run}/results/Results_final"


rule orthofinder_proteins:
    input:
        lambda wc: ORTHO_RUNS[wc.run][wc.sp],
    output:
        f"{ORTHO_DIR}/{{run}}/proteins/{{sp}}.fa",
    wildcard_constraints:
        run = "|".join(ORTHO_RUNS),
    shell:
        "cp {input} {output}"


rule orthofinder:
    input:
        lambda wc: expand(f"{ORTHO_DIR}/{wc.run}/proteins/{{sp}}.fa", sp=ORTHO_RUNS[wc.run]),
    output:
        gene_count = f"{ORTHO_DIR}/{{run}}/results/Results_final/Orthogroups/Orthogroups.GeneCount.tsv",
        orthogroups = f"{ORTHO_DIR}/{{run}}/results/Results_final/Orthogroups/Orthogroups.tsv",
        orthogroups_txt = f"{ORTHO_DIR}/{{run}}/results/Results_final/Orthogroups/Orthogroups.txt",
        stats = f"{ORTHO_DIR}/{{run}}/results/Results_final/Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv",
        duplications = f"{ORTHO_DIR}/{{run}}/results/Results_final/Gene_Duplication_Events/Duplications.tsv",
    params:
        proteins = f"{ORTHO_DIR}/{{run}}/proteins",
        outdir = f"{ORTHO_DIR}/{{run}}/results",
    wildcard_constraints:
        run = "|".join(ORTHO_RUNS),
    threads: 32
    resources:
        partition = PART["highmem"],
        mem_mb = 64000,
        time = "12:00:00",
    conda: "../envs/orthofinder.yaml"
    shell:
        """
        rm -rf {params.outdir}
        orthofinder -f {params.proteins} -t {threads} -o {params.outdir} -n final \
            -M msa -A muscle -T fasttree
        """


rule pinifolia_orthogroup_stats:
    """Per-species orthogroup statistics from the 6-species run."""
    input:
        of_results("orthofinder_6species") + "/Orthogroups/Orthogroups.txt",
    output:
        f"{ORTHO_DIR}/orthofinder_6species/orthogroup_stats.tsv",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/pinifolia_orthogroup_stats.py {input} > {output}"


rule cafe5:
    """CAFE5 base model with the TimeTree species tree: single birth-death rate,
    one gamma category, no copy-number filter."""
    input:
        gene_count = of_results("orthofinder") + "/Orthogroups/Orthogroups.GeneCount.tsv",
        tree = "config/species_tree_timetree.nwk",
    output:
        counts = f"{CAFE_DIR}/gene_counts.tsv",
        families = f"{CAFE_DIR}/Base_family_results.txt",
        change = f"{CAFE_DIR}/Base_change.tab",
        clades = f"{CAFE_DIR}/Base_clade_results.txt",
    threads: 16
    resources:
        mem_mb = 32000,
        time = "05:00:00",
    conda: "../envs/cafe5.yaml"
    shell:
        """
        python3 workflow/scripts/cafe5_input.py {input.gene_count} {output.counts}
        cafe5 --infile {output.counts} --tree {input.tree} --output_prefix {CAFE_DIR} \
            --n_gamma_cats 1 --cores {threads}
        """


rule cafe5_fdr:
    """Benjamini-Hochberg correction of the per-family CAFE5 p-values."""
    input:
        f"{CAFE_DIR}/Base_family_results.txt",
    output:
        f"{CAFE_DIR}/Base_family_results_FDR.tsv",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/cafe5_fdr_correction.py --in {input} --out {output}"


rule cafe5_enrichment:
    """Family-level Fisher's exact tests (BH correction) for GO, InterPro and
    Pfam terms in the families expanded on the H. wrightii branch; also writes
    the enrichment figure."""
    input:
        change = f"{CAFE_DIR}/Base_change.tab",
        fdr = f"{CAFE_DIR}/Base_family_results_FDR.tsv",
        orthogroups = of_results("orthofinder") + "/Orthogroups/Orthogroups.tsv",
        go = f"{ANNOT_DIR}/04.function/GO.result.xls",
        ipr = f"{ANNOT_DIR}/04.function/InterPro.result.xls",
    output:
        go = f"{ORTHO_DIR}/enrichment/GO_enrichment.tsv",
        ipr = f"{ORTHO_DIR}/enrichment/InterPro_enrichment.tsv",
        pfam = f"{ORTHO_DIR}/enrichment/Pfam_enrichment.tsv",
        fig = f"{ORTHO_DIR}/enrichment/fig_cafe5_enrichment.png",
    params:
        outdir = f"{ORTHO_DIR}/enrichment",
    conda: "../envs/analysis.yaml"
    shell:
        """
        python3 workflow/scripts/cafe5_go_enrichment.py \
            {input.change} {input.fdr} {input.orthogroups} {input.go:q} {input.ipr:q} \
            {params.outdir} Halodule_wrightii
        """


rule orthology_all:
    input:
        f"{ORTHO_DIR}/orthofinder_6species/orthogroup_stats.tsv",
        f"{CAFE_DIR}/Base_family_results_FDR.tsv",
        f"{ORTHO_DIR}/enrichment/fig_cafe5_enrichment.png",
