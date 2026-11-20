# Halodule wrightii genome: analysis code

Code for the analyses of the *Halodule wrightii* chromosome-scale genome assembly
(isolate HSG_1A).

Data: BioProject PRJNA1541528 (SRA SRR41139170–SRR41139174), genome assembly
JCFZQR000000000.

## Layout

```
config/            paths, species list, species tree
scripts/00_setup.sh
scripts/01_contamination/   FCS-adaptor and FCS-GX screening; removal of contaminant
                            contigs and the genes on them
scripts/02_genome_qc/       BUSCO, QUAST (comparison species), Merqury, GenomeScope2,
                            assembly statistics
Snakefile, workflow/        QUAST (H. wrightii) and JCVI comparative synteny
scripts/03_synteny_ks/      self-synteny, self-synteny Ks and H. wrightii–C. nodosa Ks
scripts/04_orthology_cafe5/ OrthoFinder, H. pinifolia orthogroup statistics, CAFE5,
                            GO/InterPro/Pfam enrichment
scripts/05_hic/             Hi-C contact map
scripts/06_figures/         figure scripts
scripts/07_genbank/         GenBank submission files
workflow/envs/              conda environments
```

## Inputs

1. **Sequencing-provider delivery directory** (assembly, annotation, raw reads). Set
   its location before running anything:
   ```bash
   export HALODULE_DELIVERY=/path/to/delivery
   ```
   Paths inside it are listed in `config/paths.sh`.
2. **Comparison-species genomes and Z. marina annotation**: downloaded from NCBI
   by the Snakemake workflow (accessions in `config/config.yaml`).
3. **Comparison-species annotations from the PLAZA / PSB Ghent seagrass resources**
   (*Cymodocea nodosa*, *Posidonia oceanica*, *Thalassia testudinum*,
   *Halodule pinifolia*), downloaded manually and placed at:
   ```
   results/comparative/gff/{species}.gff3
   results/comparative/proteins/{species}.pep.fa
   results/comparative/cds/Cymodocea_nodosa.cds.fa
   ```
4. **NCBI FCS** (`fcs.py`, `run_fcsadaptor.sh` and images), at `tools/fcs` or `$FCS_DIR`.

## Environments

```bash
for f in workflow/envs/*.yaml; do conda env create -n "$(basename "$f" .yaml)" -f "$f"; done
```

## Running

All commands are run from the repository root. SLURM scripts are submitted with
`sbatch`; partition names in the `#SBATCH` headers are cluster-specific.

| Step | Command |
|---|---|
| Reference link and index | `bash scripts/00_setup.sh` |
| Adaptor and contamination screening | `sbatch scripts/01_contamination/run_fcs_adaptor.sh`<br>`sbatch scripts/01_contamination/run_fcs_gx_db_download.sh`<br>`sbatch scripts/01_contamination/run_fcs_gx_screen.sh` |
| Remove contaminant contigs and their genes | `bash scripts/01_contamination/run_cleanup.sh` |
| Assembly statistics | `python3 scripts/02_genome_qc/assembly_stats.py <fai> <out>` |
| BUSCO | `sbatch scripts/02_genome_qc/run_busco.sh` |
| k-mer QV and completeness | `sbatch scripts/02_genome_qc/run_merqury.sh` |
| Genome size / heterozygosity | `bash scripts/02_genome_qc/run_genomescope2.sh` |
| QUAST and JCVI synteny | `snakemake --profile profiles/slurm --use-conda` |
| QUAST, comparison species | `sbatch scripts/02_genome_qc/run_quast_comparative.sh` |
| Self-synteny | `sbatch scripts/03_synteny_ks/run_self_synteny.slurm` |
| Ks | `sbatch scripts/03_synteny_ks/run_self_synteny_ks.slurm`<br>`sbatch scripts/03_synteny_ks/run_interspecies_ks.slurm` |
| OrthoFinder inputs | `bash scripts/04_orthology_cafe5/prepare_proteins.sh` |
| OrthoFinder (5 species) | `sbatch scripts/04_orthology_cafe5/run_orthofinder.slurm` |
| OrthoFinder (6 species, with H. pinifolia) | `sbatch scripts/04_orthology_cafe5/run_orthofinder.slurm orthofinder_6species`<br>`python3 scripts/04_orthology_cafe5/pinifolia_orthogroup_stats.py results/orthology/orthofinder_6species/results/Results_*/Orthogroups/Orthogroups.txt` |
| CAFE5 | `sbatch scripts/04_orthology_cafe5/run_cafe5.slurm` |
| Enrichment | `bash scripts/04_orthology_cafe5/run_enrichment.sh` |
| Hi-C contact map | `sbatch scripts/05_hic/run_hic.slurm` |
| Figures | `python3 scripts/06_figures/<script>.py` (run `plot_circos_self.py` before `plot_self_dotplot.py`) |
| GenBank submission | `bash scripts/07_genbank/run_table2asn.sh` |

`run_table2asn.sh` needs NCBI `table2asn` on the `PATH` and a submission template
(`TEMPLATE_SBT`, created at https://submit.ncbi.nlm.nih.gov/genbank/template/submission/).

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
