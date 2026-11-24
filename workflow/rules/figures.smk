# Figures. Each script prints the values it plots to its log in results/logs/figures/.

FIG_DIR = "results/figures"
FIG_LOG = "results/logs/figures"
REPEAT_GFF = f"{ANNOT_DIR}/01.repeat/all.gff"


rule fig_annotation_stats:
    input:
        CLEAN_GFF,
    output:
        f"{FIG_DIR}/fig_annotation_stats.png",
    log:
        f"{FIG_LOG}/fig_annotation_stats.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_annotation_stats.py > {log} 2>&1"


rule fig_circos:
    """H. wrightii superscaffolds with gene and repeat density and syntenic links to C. nodosa."""
    input:
        fai = REF + ".fai",
        bed1 = JCVI_DIR + "/halo.bed",
        bed2 = JCVI_DIR + "/cymodocea_nodosa.bed",
        links = JCVI_DIR + "/halo.cymodocea_nodosa.anchors.simple",
        repeats = REPEAT_GFF,
    output:
        f"{FIG_DIR}/fig_circos.png",
    log:
        f"{FIG_LOG}/fig_circos.log",
    resources:
        mem_mb = 16000,
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_circos.py > {log} 2>&1"


rule fig_circos_self:
    """Self-synteny circos plot; also writes the homeologous superscaffold pairs."""
    input:
        fai = REF + ".fai",
        bed = JCVI_DIR + "/halo.bed",
        anchors = JCVI_DIR + "/halo.halo2.anchors",
        repeats = REPEAT_GFF,
    output:
        fig = f"{FIG_DIR}/fig_circos_self.png",
        pairs = f"{FIG_DIR}/homeologous_scaffold_pairs.tsv",
    log:
        f"{FIG_LOG}/fig_circos_self.log",
    resources:
        mem_mb = 16000,
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_circos_self.py > {log} 2>&1"


rule fig_self_dotplot:
    input:
        fai = REF + ".fai",
        bed = JCVI_DIR + "/halo.bed",
        anchors = JCVI_DIR + "/halo.halo2.anchors",
        pairs = f"{FIG_DIR}/homeologous_scaffold_pairs.tsv",
    output:
        f"{FIG_DIR}/fig_self_dotplot.png",
    log:
        f"{FIG_LOG}/fig_self_dotplot.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_self_dotplot.py > {log} 2>&1"


rule fig_self_synteny_ks:
    input:
        JCVI_DIR + "/halo.halo2.ks",
    output:
        f"{FIG_DIR}/fig_self_synteny_ks.png",
    log:
        f"{FIG_LOG}/fig_self_synteny_ks.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_self_synteny_ks.py > {log} 2>&1"


rule fig_ks_wgd_vs_speciation:
    """Self-synteny and H. wrightii-C. nodosa Ks distributions; WGD age from the 35 Mya split."""
    input:
        wgd = JCVI_DIR + "/halo.halo2.ks",
        speciation = JCVI_DIR + "/halo_cymo.ks",
    output:
        f"{FIG_DIR}/fig_ks_wgd_vs_speciation.png",
    log:
        f"{FIG_LOG}/fig_ks_wgd_vs_speciation.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_ks_wgd_vs_speciation.py > {log} 2>&1"


rule fig_orthofinder_stats:
    input:
        of_results("orthofinder") + "/Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv",
    output:
        f"{FIG_DIR}/fig_orthofinder_stats.png",
    log:
        f"{FIG_LOG}/fig_orthofinder_stats.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_orthofinder_stats.py > {log} 2>&1"


rule fig_duplication_branches:
    input:
        of_results("orthofinder") + "/Gene_Duplication_Events/Duplications.tsv",
    output:
        f"{FIG_DIR}/fig_duplication_branches.png",
    log:
        f"{FIG_LOG}/fig_duplication_branches.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_duplication_branches.py > {log} 2>&1"


rule fig_cafe5_clade:
    input:
        f"{CAFE_DIR}/Base_clade_results.txt",
    output:
        f"{FIG_DIR}/fig_cafe5_clade_net.png",
    log:
        f"{FIG_LOG}/fig_cafe5_clade_net.log",
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_cafe5_clade.py > {log} 2>&1"


rule fig_hic_map:
    input:
        f"{HIC_OUT}/all.1mb.cool",
    output:
        f"{FIG_DIR}/fig_hic_map.png",
    log:
        f"{FIG_LOG}/fig_hic_map.log",
    resources:
        mem_mb = 32000,
    conda: "../envs/analysis.yaml"
    shell:
        "python3 workflow/scripts/plot_hic_map.py > {log} 2>&1"


rule figures_all:
    input:
        rules.fig_annotation_stats.output,
        rules.fig_circos.output,
        rules.fig_circos_self.output,
        rules.fig_self_dotplot.output,
        rules.fig_self_synteny_ks.output,
        rules.fig_ks_wgd_vs_speciation.output,
        rules.fig_orthofinder_stats.output,
        rules.fig_duplication_branches.output,
        rules.fig_cafe5_clade.output,
        rules.fig_hic_map.output,
