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
| 9a | AMR genes and point mutations (organism from GTDB-Tk) | AMRFinderPlus |
| 9b | SCCmec typing (*S. aureus* only) | staphopia-sccmec |
| 9c | Biofilm regulator genes (*Salmonella*, *S. aureus*) | Prokka annotation + VFDB |
| 10 | Closest public strains (top N per sample) | NCBI datasets, skani |
| 11 | SNPs against each of the top N strains | snippy |
| 12 | Intrinsic vs acquired check: CARD on the top N strains | ABRicate |
| 13 | Strain-specific DNA: contigs not found in the top N strains, and their genes | minimap2, seqkit |
| 14 | One core-SNP tree per species | snippy-core, IQ-TREE |
| 15 | Summary table, one row per isolate | – |

Every step skips samples that already have output, so if a run stops (error, disconnect) you can simply run it again to continue.

## Requirements

Linux with conda (miniforge recommended) and four conda environments:

- `workshop`: falco, multiqc, seqkit, fastp, shovill, bandage, quast, prokka, mlst, abricate, minimap2
- `gtdbtk`: gtdbtk (with its reference database), ncbi-datasets-cli, skani, unzip
- `snippy`: snippy, iqtree
- `amr`: ncbi-amrfinderplus, staphopia-sccmec (optional; steps 9a/9b are skipped with a warning if missing)

Create the `amr` environment once with:

```bash
conda create -n amr -c conda-forge -c bioconda ncbi-amrfinderplus staphopia-sccmec
conda activate amr && amrfinder -u      # downloads the AMRFinderPlus database
```

Defaults assume 8 threads and 16 GB RAM for assembly. GTDB-Tk needs its own large reference database and substantial memory. Step 10 needs internet access to download NCBI genomes.

## Inputs

Paired-end reads (`.fastq.gz`), one folder per isolate. The folder name becomes the sample name. Inside each folder the pipeline looks for an `*_R1*` or `*_1` file and its matching R2 file, e.g. `IPB47_S23_L001_R1_001.fastq.gz`.

Set the inputs in the **Settings** block at the top of `pathogen_pipeline.sh`:

| Setting | Meaning | Default |
|---|---|---|
| `SAMPLE_DIRS` | List of isolate folders | `~/ipb_batch1/IPB{1..8}/ ~/ipb_batch2/IPB{47,48}/` |
| `OUT` | Output folder | `~/pathogen_meat` |
| `THREADS` | CPU threads | `8` |
| `TOP_N` | Closest public strains kept per sample | `3` |
| `MIN_AF` | Minimum aligned fraction (%) for skani hits | `50` |
| `UNIQUE_PCT` | A contig is "strain-specific" if less than this % aligns to relatives | `50` |
| `ASSEMBLY_LEVEL` | NCBI download filter, empty for all or `complete` | empty |

## How to run

```bash
# edit the Settings block first, then run inside tmux so it survives a disconnect
tmux new -s pathogen
bash pathogen_pipeline.sh
```

Everything printed is also saved to `pipeline.log` in the output folder.

## Outputs

All under `OUT`:

| Folder / file | Contents |
|---|---|
| `results/summary.tsv` | **Main result.** One row per isolate: contigs, assembly size, GTDB species and ANI, closest public strain, ANI, SNPs, ResFinder/CARD/VFDB genes, CARD genes also in relatives (intrinsic), strain-specific bp, plasmid replicons, AMRFinderPlus genes and point mutations, SCCmec type, biofilm genes present/absent |
| `01_qc/` | falco reports, MultiQC report, read stats |
| `02_trim/` | trimmed reads, fastp reports |
| `03_assembly/`, `04_graph/` | shovill assemblies, Bandage graph images |
| `05_quast/` | QUAST assembly report |
| `06_annotation/` | Prokka annotation |
| `07_species/` | 16S sequences, MLST |
| `08_safety/` | ABRicate tables per database, plus summaries |
| `09_gtdbtk/` | GTDB-Tk classification, `species.tsv` |
| `10_closest/` | NCBI genomes, skani hits, top N strains, snippy SNPs, CARD on relatives |
| `12_accessory/` | contig uniqueness, strain-specific contigs and genes |
| `13_trees/` | core-SNP alignment and IQ-TREE tree per species |
| `14_amrfinder/` | AMRFinderPlus per sample, `amrfinder_all.tsv` |
| `15_sccmec/` | SCCmec typing |
| `16_biofilm/` | biofilm gene tables and per-species presence/absence matrix |
