# pathogen_meat

An automated whole-genome sequencing (WGS) pipeline for bacterial isolates from meat. It runs on paired-end Illumina reads, with one isolate per folder. For each isolate it assembles and annotates the genome, identifies the species, screens for antimicrobial resistance, virulence, plasmid and biofilm genes, finds the closest public strains, and builds one core-SNP tree per species. The results are collected in a single summary table.

This repository holds the code only. Raw reads and results will be deposited separately (Zenodo / Dataverse).

## What it does

| Step | What | Tool |
|---|---|---|
| 1 | Link the reads into `data/SAMPLE_R1/R2.fastq.gz` | – |
| 2 | Read QC | falco, MultiQC, seqkit |
| 3 | Trimming | fastp |
| 4 | Assembly and assembly graph | shovill, Bandage |
| 5 | Assembly metrics (all samples in one report) | QUAST |
| 6 | Annotation | Prokka |
| 7 | 16S extraction and MLST | seqkit, mlst |
| 8 | Safety screen: ResFinder, CARD, VFDB, PlasmidFinder | ABRicate |
| 9 | Species identification | GTDB-Tk |
| 9a | AMR genes (all samples) and point mutations (species AMRFinderPlus supports, from GTDB-Tk) | AMRFinderPlus |
| 9b | SCCmec typing (all samples) | staphopia-sccmec |
| 9c | Biofilm genes, all samples (gene lists for *Salmonella*, *Staphylococcus* — regulators, the *ica* operon, the MSCRAMM adhesins *fnbA/fnbB*, *clfA/clfB*, *cna*, *bbp*, *fbe*, and the surface-protein genes *srtA*, *atl*, *ebpS*, *fbp*, *cbp* — and *Proteus*; all lists for other genera). Also writes where each gene sits, so step 16 can call it core or acquired | Prokka annotation + VFDB |
| 10 | Closest public strains (top N per sample) | NCBI datasets, skani |
| 11 | SNPs against each of the top N strains | snippy |
| 12 | Intrinsic vs acquired check: CARD on the top N strains | ABRicate |
| 13 | Strain-specific DNA: contigs not found in the top N strains, and their genes | minimap2, seqkit |
| 14 | One core-SNP tree per species | snippy-core, IQ-TREE |
| 14b | Delete downloaded NCBI genomes that are not a top hit (set `KEEP_REFS=yes` to keep them) | – |
| 16 | **Core or acquired?** Mobile genetic elements - plasmids, prophages, IS elements, integrons, conjugation machinery - and then every AMR, stress and virulence gene placed on them and called core or acquired ([docs/core_vs_acquired.md](docs/core_vs_acquired.md)) | MOB-suite, PhiSpy, ISEScan, IntegronFinder, CONJscan |
| 15 | Summary table, one row per isolate | – |

Every step skips samples that already have output, so if a run stops (error, disconnect) you can simply run it again to continue.

## Requirements

Linux with conda (miniforge recommended) and these conda environments, each with a file in `envs/`:

| Environment | Tools | Create with |
|---|---|---|
| `workshop` | falco, multiqc, seqkit, fastp, shovill, bandage, quast, prokka, mlst, abricate, minimap2 | `conda env create -f envs/workshop.yml` |
| `gtdbtk` | gtdbtk, ncbi-datasets-cli, skani, unzip | `conda env create -f envs/gtdbtk.yml` |
| `snippy` | snippy, iqtree | `conda env create -f envs/snippy.yml` |
| `amr` (optional) | ncbi-amrfinderplus, staphopia-sccmec | `conda env create -f envs/amr.yml`, then `conda activate amr && amrfinder -u` |
| `sra` (only to download reads) | sra-tools, entrez-direct, pigz | `conda env create -f envs/sra.yml` |
| `mge` (optional, step 16) | mob_suite, phispy, isescan, integron_finder, macsyfinder | `conda env create -f envs/mge.yml`, then `conda activate mge && mob_init && macsydata install CONJScan` |

Steps 9a/9b are skipped with a warning if `amr` is missing, and so is step 16 if `mge` is missing.

The files in `envs/` are not pinned. Each run saves the exact versions it used in `OUT/versions/` (one `conda env export` per environment, plus `versions.txt` with the GTDB-Tk, ABRicate and AMRFinderPlus database versions); use those files to rebuild a published run exactly.

**GTDB-Tk database.** GTDB-Tk needs its reference data (about 100 GB, see the [GTDB-Tk install guide](https://ecogenomics.github.io/GTDBTk/installing/index.html)). Point the environment at it once:

```bash
conda env config vars set -n gtdbtk GTDBTK_DATA_PATH=/path/to/gtdbtk_db/releaseXXX
```

The pipeline stops at the start if this is not set. Species names can change between GTDB releases, so use the same release when reproducing a result.

Defaults assume 8 threads and 16 GB RAM for assembly. GTDB-Tk needs substantial memory. Step 10 needs internet access to download NCBI genomes.

## Inputs

Paired-end reads (`.fastq.gz`), one folder per isolate. The folder name becomes the sample name. Inside each folder the pipeline looks for an `*_R1*` or `*_1` file and its matching R2 file, e.g. `IPB47_S23_L001_R1_001.fastq.gz`.

Set the inputs in the **Settings** block at the top of `pathogen_pipeline.sh`, or give them on the command line without editing the script, e.g. `READS_DIR=~/run2/reads OUT=~/run2/out bash pathogen_pipeline.sh`:

| Setting | Meaning | Default |
|---|---|---|
| `SAMPLE_DIRS` | List of isolate folders | `~/ipb_batch1/IPB{1..8}/ ~/ipb_batch2/IPB{47,48}/` |
| `READS_DIR` | Folder with one sub-folder per isolate; when set it replaces `SAMPLE_DIRS` | unset |
| `OUT` | Output folder (must not be the folder the script lives in) | `~/pathogen_meat_rerun/out` |
| `THREADS` | CPU threads | `8` |
| `TOP_N` | Closest public strains kept per sample | `3` |
| `MIN_AF` | Minimum aligned fraction (%) for skani hits | `50` |
| `UNIQUE_PCT` | A contig is "strain-specific" if less than this % aligns to relatives | `50` |
| `ASSEMBLY_LEVEL` | NCBI download filter, empty for all or `complete` | empty |
| `KEEP_REFS` | `yes` keeps every downloaded NCBI genome; otherwise only each sample's top N are kept after step 14 (saves up to hundreds of GB) | `no` |
| `MGE` | `no` switches step 16 (mobile elements) off | `yes` |
| `CONJSCAN` | `no` skips the conjugation-system search inside step 16 | `yes` |
| `FLANK_KB` | An IS element this close to a gene counts as flanking it | `10` |
| `SHORT_CONTIG_BP` | Contigs shorter than this are too short to judge a gene's context | `20000` |
| `PF_MINID` / `PF_MINCOV` | Identity and coverage for the strict PlasmidFinder call in step 16e | `95` / `80` |

## How to run

```bash
# edit the Settings block first, then run inside tmux so it survives a disconnect
tmux new -s pathogen
bash pathogen_pipeline.sh
```

Results go to `OUT` (by default `~/pathogen_meat_rerun/out`), never to the folder holding the script. Each run writes to one folder and is resumed by running the same command again; to start a separate analysis, give a different `OUT`.

Everything printed is also saved to `pipeline.log` in the output folder.

## Reproducing the published analysis from SRA

The raw reads are in NCBI BioProject [PRJNA1571801](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1571801) (10 isolates, IPB1-IPB8, IPB47, IPB48; Illumina MiSeq, paired-end).

```bash
git clone https://github.com/nathaliaraquelx/pathogen_meat ~/pathogen_meat_rerun
cd ~/pathogen_meat_rerun
conda env create -f envs/sra.yml                      # once
conda activate sra
bash fetch_sra_reads.sh PRJNA1571801 reads             # reads/IPB1/IPB1_R1.fastq.gz ...
conda deactivate
READS_DIR=reads OUT=~/pathogen_meat_rerun/out bash pathogen_pipeline.sh
bash compare_runs.sh /path/to/original/output ~/pathogen_meat_rerun/out
```

`fetch_sra_reads.sh` names each isolate folder after the SRA library name, and exits with a message if the BioProject has no public runs yet. `compare_runs.sh` reports whether read counts, GTDB-Tk species, MLST, QUAST, ABRicate and AMRFinderPlus results match, and lists every differing cell of `summary.tsv`. Steps 10-14 search the NCBI genomes available on the day of the run, so the closest strains, SNP counts and trees can change as NCBI adds genomes.

## Outputs

All under `OUT`:

| Folder / file | Step | Contents |
|---|---|---|
| `results/summary.tsv` | 15 | **Main result.** One row per isolate: contigs, assembly size, GTDB species and ANI, closest public strain, ANI, SNPs, ResFinder/CARD/VFDB genes, CARD genes also in relatives (intrinsic), strain-specific bp, plasmid replicons, AMRFinderPlus genes and point mutations, SCCmec type, biofilm genes present/absent, and from step 16 the strict plasmid replicons, plasmid bp, prophage/integron/IS counts and the acquired, core and undetermined AMR and virulence genes |
| `01_qc/` | 2 | falco reports, MultiQC report, read stats |
| `02_trim/` | 3 | trimmed reads, fastp reports |
| `03_assembly/`, `04_graph/` | 4 | shovill assemblies, Bandage graph images |
| `05_quast/` | 5 | QUAST assembly report |
| `06_annotation/` | 6 | Prokka annotation |
| `07_species/` | 7 | 16S sequences, MLST |
| `08_safety/` | 8 | ABRicate tables per database, plus summaries |
| `09_gtdbtk/` | 9 | GTDB-Tk classification, `species.tsv` |
| `10_closest/` | 10-12 | NCBI genomes and skani hits, top N strains (10), all samples' top hits in `top_hits_all.tsv`; snippy SNPs in `SAMPLE/snippy_ACCESSION/` (11); CARD on relatives in `SAMPLE/card_relatives.tab`, the other databases on the relatives in `SAMPLE/*_relatives.tab` and `SAMPLE/relatives_genes.tsv` (12) |
| `12_accessory/` | 13 | contig uniqueness, strain-specific contigs and genes |
| `13_trees/` | 14 | core-SNP alignment and IQ-TREE tree per species |
| `14_amrfinder/` | 9a | AMRFinderPlus per sample, `amrfinder_all.tsv` |
| `17_mge/` | 16 | Per sample: `mob/contig_report.txt` (plasmid or chromosome per contig, replicon, relaxase, MPF, *oriT*, mobility), `phispy/` (prophages), `isescan.tsv`, `integrons.tsv`, `conjscan.tsv`, `plasmidfinder_strict.tab` |
| `18_context/` | 16 | `SAMPLE_gene_context.tsv` (every gene hit with its element context), `SAMPLE_calls.tsv` (core / acquired / undetermined per gene, with the evidence), and both pooled as `all_*.tsv` |
| `15_sccmec/` | 9b | SCCmec typing |
| `16_biofilm/` | 9c | biofilm gene tables, per-species presence/absence matrix, and `SAMPLE.loci.tsv` (contig and position of each gene found) |
| `versions/` | start | conda environment exports and database versions used for this run |

Folder numbers do not always match step numbers, because steps were added later; the Step column gives the step. Step 11 has no folder of its own: its output is inside `10_closest/`.
