# Halodule wrightii genome: analysis workflow

Snakemake workflow for the analyses of the *Halodule wrightii* chromosome-scale
genome assembly (isolate HSG_1A).

Data: BioProject PRJNA1541528 (SRA SRR41139170–SRR41139174), genome assembly
JCFZQR000000000.

## Layout

```
Snakefile                 entry point
config/config.yaml        input locations and settings
config/excluded_contigs.tsv   contigs removed as contamination (FCS-GX EXCLUDE)
config/species_tree_timetree.nwk   species tree for CAFE5
workflow/rules/           rules, one file per stage
workflow/scripts/         scripts called by the rules
workflow/envs/            conda environments (created by Snakemake)
profiles/slurm/           SLURM profile
```

| Rule file | Stage |
|---|---|
| `contamination.smk` | reference link; FCS-adaptor and FCS-GX screening; removal of the contaminant contigs and the genes on them; one protein per gene |
| `genome_qc.smk` | assembly statistics, QUAST, BUSCO, Merqury QV and k-mer completeness, GenomeScope2 |
| `comparative.smk` | NCBI downloads, JCVI synteny with each comparison species, dot plots, H. wrightii–C. nodosa macrosynteny |
| `synteny_ks.smk` | self-synteny, self-synteny Ks, H. wrightii–C. nodosa Ks |
| `orthology.smk` | OrthoFinder (5 species; 6 species with H. pinifolia), CAFE5, FDR correction, GO/InterPro/Pfam enrichment |
| `hic.smk` | Hi-C alignment, pairs, contact matrix |
| `figures.smk` | figures |
| `genbank.smk` | GenBank submission files |

## Inputs

All input locations are set in `config/config.yaml`; edit them to match your system.
By default they point to `data/` and `tools/` in the repository (both ignored by git):

| Setting | Input |
|---|---|
| `data_dir` | sequencing-provider data: assembly, annotation, raw Illumina WGS and Hi-C reads (paths inside it under `data_files:`) |
| `psb:` | *Cymodocea nodosa*, *Posidonia oceanica*, *Thalassia testudinum* and *Halodule pinifolia* annotations (GFF3, proteins) and *C. nodosa* CDS from the PSB Ghent Seagrass Database (bioinformatics.psb.ugent.be/gdb/seagrasses/) |
| `comparative:` | NCBI accessions of the comparison-species genomes (downloaded by the workflow; the *Zostera marina* annotation comes from the same download) |
| `fcs:` | NCBI FCS installation and FCS-GX database (downloaded by the workflow if missing; ~500 GB). FCS-GX needs ~500 GB RAM; `run: false` skips the screening. The cleanup uses `config/excluded_contigs.tsv` either way |
| `genbank:` | NCBI `table2asn` and submission template (https://submit.ncbi.nlm.nih.gov/genbank/template/submission/); an empty template skips the `.sqn` step |
| `partitions:` | SLURM partition names |

## Running

Requires Snakemake ≥ 8 with the `cluster-generic` executor plugin, and conda.
From the repository root:

```bash
snakemake --profile profiles/slurm
```

`snakemake --profile profiles/slurm -n` lists the jobs without running them.
Single stages can be run by naming their final rule, e.g.
`snakemake --profile profiles/slurm genome_qc_all` (`contamination_all`,
`genome_qc_all`, `comparative_all`, `synteny_ks_all`, `orthology_all`, `hic_all`,
`figures_all`, `genbank_all`).

## Outputs

```
results/contamination/   cleaned assembly and annotation, FCS reports
results/genome_qc/       assembly statistics, QUAST, BUSCO, Merqury, GenomeScope2
results/comparative/     JCVI files, dot plots, macrosynteny plot, Ks
results/orthology/       OrthoFinder, CAFE5, enrichment
results/hic/             pairs, .cool and .mcool
results/figures/         figures
results/genbank/         submission files
```

## Software

| Tool | Version |
|---|---|
| NCBI FCS-adaptor / FCS-GX | 0.5.5 / 0.5.5 (GX database build 2023-01-24) |
| BUSCO | 6.1.0 (embryophyta_odb10) |
| QUAST | 5.2.0 |
| Merqury / Meryl | 1.3 / 1.4.1 |
| GenomeScope2 | 2.0 |
| JCVI (MCScan) | 1.4.25; Ks: 1.4.8 with MUSCLE 3.8.1551 and PAML |
| OrthoFinder | 3.1.5 (DIAMOND 2.2.8, MUSCLE 5.3, FastTree 2.2.0) |
| CAFE5 | 5.1.0 |
| BWA / samtools | 0.7.17 / 1.18 |
| pairtools / cooler | TBD / 0.10.4 |

## License

MIT (see `LICENSE`).
