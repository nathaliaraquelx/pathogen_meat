#!/usr/bin/env bash
# ============================================================================
#  Automated isolate WGS pipeline — pathogenic isolates
# ============================================================================
#  What it does, for every folder in SAMPLE_DIRS (one isolate per folder):
#    1  link reads            data/SAMPLE_R1.fastq.gz, data/SAMPLE_R2.fastq.gz
#    2  QC                    falco + MultiQC
#    3  trim                  fastp
#    4  assemble              shovill (genome size estimated per sample)
#    5  assembly metrics      QUAST (all samples in one report)
#    6  annotate              Prokka
#    7  16S + MLST
#    8  safety screen         ABRicate: ResFinder, CARD, VFDB, PlasmidFinder
#    9  species               GTDB-Tk (all samples in one run)
#    9a AMR + point mutations AMRFinderPlus, --organism from GTDB-Tk species
#    9b SCCmec type           staphopia-sccmec (S. aureus isolates only)
#    9c biofilm regulators    presence/absence from the Prokka genes (+ VFDB)
#   10  closest strains       NCBI genomes of each species + skani (top N per sample)
#   11  SNPs                  snippy vs each sample's top N strains
#   12  intrinsic check       CARD on those top N strains (compare with step 8)
#   13  strain-specific DNA   contigs not found in the top N strains + their genes
#   14  core-SNP tree         one tree per species (snippy-core + IQ-TREE)
#   16  mobile elements       plasmids (mob_recon), prophages (PhiSpy), IS
#                             (ISEScan), integrons (IntegronFinder), conjugation
#                             systems (CONJscan); then every AMR and virulence
#                             gene is placed on those elements and called core
#                             or acquired (18_context/)
#   15  summary table         results/summary.tsv, one row per isolate
#
#  Usage:   ~/miniforge3/bin/tmux new -s pathogen
#           bash ~/pathogen_meat/pathogen_pipeline.sh
#
#  Re-running is safe: every step skips samples that already have output,
#  so if it stops (error, disconnect) just run it again to continue.
#  Everything printed is also saved in pipeline.log.
#
#  Needs the conda environments workshop, gtdbtk, snippy (files in envs/),
#  plus ONE NEW environment "amr" for steps 9a and 9b. Create it once with:
#
#      conda create -n amr -c conda-forge -c bioconda ncbi-amrfinderplus staphopia-sccmec
#      conda activate amr && amrfinder -u      # downloads the AMRFinderPlus database
#
#  (kept separate from "workshop" so the new tools cannot break the old ones).
#  PlasmidFinder (step 8) needs nothing new: it ships with ABRicate.
#  If the "amr" env is missing, steps 9a/9b are skipped with a WARNING and the
#  rest of the pipeline still runs.
# ============================================================================

# ---- Settings --------------------------------------------------------------
# One folder per isolate. Reads are found inside each folder (any *_R1*/*_1 name,
# e.g. IPB47_S23_L001_R1_001.fastq.gz).
#
# Every setting can also be given on the command line without editing this file:
#   READS_DIR=~/run2/reads OUT=~/run2 bash pathogen_pipeline.sh
# READS_DIR = a folder holding one sub-folder per isolate (as made by
# fetch_sra_reads.sh); when set, it replaces SAMPLE_DIRS.
if [ -n "${READS_DIR:-}" ]; then
  READS_DIR=$(readlink -f "$READS_DIR")     # absolute, the script changes folder below
  SAMPLE_DIRS=( "$READS_DIR"/*/ )
else
  SAMPLE_DIRS=( ~/ipb_batch1/IPB{1..8}/ ~/ipb_batch2/IPB{47,48}/ )
fi
# Output folder. The default is a folder of its own, NOT ~/pathogen_meat: that
# folder holds the first (2025) run and must not be written into again, or the
# published results are overwritten in place. Give OUT= on the command line to
# write somewhere else.
OUT=${OUT:-~/pathogen_meat_rerun/out}
THREADS=${THREADS:-8}
TOP_N=${TOP_N:-3}                       # closest public strains per sample
MIN_AF=${MIN_AF:-50}
UNIQUE_PCT=${UNIQUE_PCT:-50}            # contig "unique" if < this % in relatives
# NCBI download filter for step 10. Leave empty for all genomes of the species,
# or use "complete" if a species has thousands of genomes.
ASSEMBLY_LEVEL=${ASSEMBLY_LEVEL:-""}
# After step 14, delete the downloaded NCBI genomes that are not among any
# sample's top N (they can take hundreds of GB). Set KEEP_REFS=yes to keep all.
KEEP_REFS=${KEEP_REFS:-no}
# Step 16, mobile genetic elements. MGE=no switches the whole step off.
MGE=${MGE:-yes}
CONJSCAN=${CONJSCAN:-yes}               # needs the CONJscan models (see envs/mge.yml)
FLANK_KB=${FLANK_KB:-10}                # an IS this close to a gene counts as flanking
SHORT_CONTIG_BP=${SHORT_CONTIG_BP:-20000}   # shorter contigs cannot show the context
CORE_PCT=${CORE_PCT:-90}                # chromosomal contig this well shared with
                                        # the relatives = core, for the genes no
                                        # ABRicate database covers (step 9c names)
# PlasmidFinder thresholds for the second, strict replicon call in step 16e.
# ABRicate's own defaults are 80% identity and 0% coverage, so a short partial
# rep hit passes step 8; here a replicon must also be nearly full length.
PF_MINID=${PF_MINID:-95}
PF_MINCOV=${PF_MINCOV:-80}

# ---- Start -----------------------------------------------------------------
SCRIPT_DIR=$(dirname "$(readlink -f "$0")")
# Results must not land in the clone itself: git status would then list every
# result file, and a later "git clean" or a fresh clone would lose them.
mkdir -p $OUT
if [ "$(readlink -f "$OUT")" = "$SCRIPT_DIR" ]; then
  echo "ERROR: OUT is the folder the script lives in ($SCRIPT_DIR)."
  echo "       Give a separate folder, e.g.  OUT=~/pathogen_meat_rerun/out bash $0"
  exit 1
fi
cd $OUT
exec > >(tee -a pipeline.log) 2>&1
echo "===== pipeline started $(date) ====="
echo "Output folder: $(pwd)   threads: $THREADS"
source "$(conda info --base)/etc/profile.d/conda.sh"

# Stop early if a required environment or the GTDB-Tk database is missing,
# instead of failing hours later.
for env in workshop gtdbtk snippy; do
  conda activate $env 2>/dev/null || { echo "ERROR: conda env '$env' not found (see envs/ and the README)"; exit 1; }
done
conda activate gtdbtk
if [ ! -d "${GTDBTK_DATA_PATH:-}" ]; then
  echo "ERROR: GTDBTK_DATA_PATH is not set to the GTDB-Tk database folder (now: '${GTDBTK_DATA_PATH:-}')."
  echo "       Set it once with:  conda env config vars set -n gtdbtk GTDBTK_DATA_PATH=/path/to/gtdbtk_db/releaseXXX"
  exit 1
fi
conda deactivate

# Record software and database versions, so a later run can be compared fairly.
mkdir -p versions
for env in workshop gtdbtk snippy amr mge; do
  conda env export -n $env --no-builds > versions/$env.yml 2>/dev/null || rm -f versions/$env.yml
done
{
  echo "date: $(date)"
  echo "pipeline commit: $(git -C "$SCRIPT_DIR" rev-parse HEAD 2>/dev/null || echo unknown)"
  conda activate gtdbtk
  echo "GTDBTK_DATA_PATH: $GTDBTK_DATA_PATH"
  echo "GTDB-Tk: $(gtdbtk --version 2>/dev/null | grep -im1 version)"
  echo "GTDB-Tk database:"; cat "$GTDBTK_DATA_PATH"/metadata/metadata.txt 2>/dev/null | sed 's/^/  /'
  conda activate workshop
  echo "ABRicate databases:"; abricate --list 2>/dev/null | sed 's/^/  /'
  if conda activate amr 2>/dev/null; then
    echo "AMRFinderPlus:"; amrfinder --version 2>/dev/null | sed 's/^/  software /'
    amrfinder --database_version 2>/dev/null | sed 's/^/  /'
  fi
  if conda activate mge 2>/dev/null; then
    echo "Mobile element tools (step 16):"
    echo "  mob_recon $(mob_recon --version 2>&1 | head -n 1)"
    echo "  PhiSpy $(PhiSpy.py --version 2>&1 | head -n 1)"
    echo "  ISEScan $(isescan.py --version 2>&1 | head -n 1)"
    echo "  IntegronFinder $(integron_finder --version 2>&1 | head -n 1)"
    echo "  macsyfinder $(macsyfinder --version 2>&1 | head -n 1)"
    echo "  CONJscan models: $(macsydata list 2>/dev/null | tr '\n' ' ')"
    echo "  MOB-suite database: $(ls -l $(python3 -c 'import mob_suite,os;print(os.path.dirname(mob_suite.__file__))')/databases 2>/dev/null | wc -l) files"
    echo "  PlasmidFinder strict thresholds: ${PF_MINID}% identity, ${PF_MINCOV}% coverage; IS flank: ${FLANK_KB} kb"
  fi
  conda deactivate
} > versions/versions.txt 2>&1



# ---- 1) Link the reads into data/ -------------------------------------------
# Links, not copies (saves disk). Finds *_R1*/*_1 files inside each folder and
# links them by absolute path, so the links work from any directory.
mkdir -p data
# remove broken links left by earlier runs (they only point at nothing)
find data -maxdepth 1 -xtype l -print -delete | sed 's/^/removed broken link: /'
SAMPLES=""
LINK_ERRORS=0
for d in "${SAMPLE_DIRS[@]}"; do
  s=$(basename "$d")
  if [ ! -d "$d" ]; then
    echo "ERROR: folder $d not found"; LINK_ERRORS=1; continue
  fi
  d=$(readlink -f "$d")
  SAMPLES="$SAMPLES $s"
  [ -r data/${s}_R1.fastq.gz ] && [ -r data/${s}_R2.fastq.gz ] && continue
  r1=$(find "$d" -maxdepth 2 \( -name "*_R1*.f*q.gz" -o -name "*_1.f*q.gz" \) | sort | head -n 1)
  n=$(find "$d" -maxdepth 2 \( -name "*_R1*.f*q.gz" -o -name "*_1.f*q.gz" \) | wc -l)
  if [ -z "$r1" ]; then echo "ERROR: no R1 file in $d"; LINK_ERRORS=1; continue; fi
  [ $n -gt 1 ] && echo "WARNING: $n R1 files in $d - using $(basename "$r1") only"
  r1=$(readlink -f "$r1")
  b=$(basename "$r1")
  if [[ $b == *_R1* ]]; then b2=${b/_R1/_R2}; else b2=${b/_1./_2.}; fi
  r2=$(dirname "$r1")/$b2
  if [ ! -e "$r2" ]; then echo "ERROR: no R2 for $r1 (expected $r2)"; LINK_ERRORS=1; continue; fi
  r2=$(readlink -f "$r2")
  ln -sfn "$r1" data/${s}_R1.fastq.gz
  ln -sfn "$r2" data/${s}_R2.fastq.gz
  echo "linked $s: $r1 + $(basename "$r2")"
done
SAMPLES=$(echo $SAMPLES)    # trim spaces
# every sample must have two readable, non-empty read files before anything runs
for s in $SAMPLES; do
  for r in R1 R2; do
    f=data/${s}_${r}.fastq.gz
    if [ ! -r $f ] || [ ! -s $f ]; then
      echo "ERROR: $f is missing, unreadable or empty (points to: $(readlink $f 2>/dev/null || echo nothing))"
      LINK_ERRORS=1
    fi
  done
done
if [ $LINK_ERRORS -ne 0 ]; then
  echo "===== STOPPED: fix the read files above, then run the pipeline again ====="
  exit 1
fi
echo "Samples ($(echo $SAMPLES | wc -w)): $SAMPLES"


# ---- 2-8) Assembly, annotation, typing, safety (env workshop) --------------
conda activate workshop
export QT_QPA_PLATFORM=offscreen
mkdir -p 01_qc 02_trim 03_assembly 04_graph 05_quast 06_annotation 07_species 08_safety

seqkit stats -T $(for s in $SAMPLES; do echo data/${s}_R1.fastq.gz data/${s}_R2.fastq.gz; done) > 01_qc/read_stats.tsv

for s in $SAMPLES; do
  echo "----- $s: QC, trim, assembly, annotation $(date '+%H:%M')"

# 2 QC
  if [ ! -e 01_qc/$s/R2 ]; then
    mkdir -p 01_qc/$s                  # falco cannot create nested folders itself
    falco -o 01_qc/$s/R1 data/${s}_R1.fastq.gz
    falco -o 01_qc/$s/R2 data/${s}_R2.fastq.gz
  fi

  # 3 trim
  if [ ! -s 02_trim/$s/fastp.json ]; then
    mkdir -p 02_trim/$s
    fastp -i data/${s}_R1.fastq.gz -I data/${s}_R2.fastq.gz \
      -o 02_trim/$s/R1.trim.fastq.gz -O 02_trim/$s/R2.trim.fastq.gz \
      --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 30 \
      --thread $THREADS --html 02_trim/$s/fastp.html --json 02_trim/$s/fastp.json
  fi

  # 4 assembly + graph picture
  if [ ! -s 03_assembly/$s/contigs.fa ]; then
    shovill --R1 02_trim/$s/R1.trim.fastq.gz --R2 02_trim/$s/R2.trim.fastq.gz \
      --outdir 03_assembly/$s --depth 100 --cpus $THREADS --ram 16 --force
  fi
  if [ ! -s 03_assembly/$s/contigs.fa ]; then echo "ERROR: assembly failed for $s"; continue; fi
  gfa=$(ls 03_assembly/$s/*.gfa 2>/dev/null | head -n 1)
  if [ -n "$gfa" ] && [ ! -s 04_graph/$s/assembly_graph.png ]; then
    mkdir -p 04_graph/$s
    Bandage info  $gfa > 04_graph/$s/bandage_info.txt
    Bandage image $gfa 04_graph/$s/assembly_graph.png
  fi

  # 6 annotation
  if [ ! -s 06_annotation/$s/$s.gff ]; then
    prokka --outdir 06_annotation/$s --prefix $s --kingdom Bacteria --strain $s \
      --cpus $THREADS --force 03_assembly/$s/contigs.fa
  fi

  # 7 16S + MLST
  seqkit grep -n -r -p "16S" 06_annotation/$s/$s.ffn > 07_species/${s}_16S.fa
  mlst --label $s 03_assembly/$s/contigs.fa > 07_species/${s}_mlst.tab

  # 8 safety screen
  mkdir -p 08_safety/$s
  for db in resfinder card vfdb plasmidfinder; do
    [ -s 08_safety/$s/$db.tab ] || abricate --db $db 03_assembly/$s/contigs.fa > 08_safety/$s/$db.tab
  done
done

# combined reports
multiqc -f -o 01_qc 01_qc 02_trim
ASSEMBLED=$(for s in $SAMPLES; do [ -s 03_assembly/$s/contigs.fa ] && echo $s; done)
quast $(for s in $ASSEMBLED; do echo 03_assembly/$s/contigs.fa; done) \
  -l $(echo $ASSEMBLED | tr ' ' ',') -o 05_quast -t $THREADS > /dev/null
cat 07_species/*_mlst.tab > 07_species/mlst_summary.tab
for db in resfinder card vfdb plasmidfinder; do
  abricate --summary 08_safety/*/$db.tab > 08_safety/${db}_summary.tab
done


# ---- 9) Species with GTDB-Tk (env gtdbtk) ----------------------------------
conda activate gtdbtk
GTDB=09_gtdbtk/out/gtdbtk.bac120.summary.tsv
mkdir -p 09_gtdbtk/genomes
for s in $ASSEMBLED; do cp -u 03_assembly/$s/contigs.fa 09_gtdbtk/genomes/$s.fa; done
if [ ! -s $GTDB ] || [ $(tail -n +2 $GTDB | wc -l) -lt $(echo $ASSEMBLED | wc -w) ]; then
  echo "----- GTDB-Tk on $(echo $ASSEMBLED | wc -w) genomes $(date '+%H:%M')"
  gtdbtk classify_wf --genome_dir 09_gtdbtk/genomes --extension fa \
    --out_dir 09_gtdbtk/out --cpus $THREADS
fi

# sample <tab> species (folder-safe, e.g. Latilactobacillus_sakei) <tab> NCBI name
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
  { sp=$h["classification"]; sub(/.*s__/,"",sp); if(sp=="" || sp ~ /Unclassified/) next;
    ncbi=sp; gsub(/_[A-Z]+/,"",ncbi); safe=sp; gsub(/ /,"_",safe);
    print $h["user_genome"]"\t"safe"\t"ncbi }' $GTDB > 09_gtdbtk/species.tsv
echo "Species found:"; cut -f2 09_gtdbtk/species.tsv | sort | uniq -c

# AMRFinderPlus --organism, from the GTDB-Tk call (only species it supports for
# point mutations); prints nothing for other species, which get the gene screen.
organism_of () {
  local sp=$(awk -F'\t' -v s=$1 '$1==s {print $2}' 09_gtdbtk/species.tsv 2>/dev/null)
  case "$sp" in
    Salmonella_*)                        echo Salmonella ;;
    Staphylococcus_aureus*)              echo Staphylococcus_aureus ;;
    Staphylococcus_pseudintermedius*)    echo Staphylococcus_pseudintermedius ;;
  esac
}

# Gene list used for the biofilm screen (step 9c). Every sample gets one:
# Salmonella, Staphylococcus (any species), Proteus, or Other (all lists).
biofilm_group_of () {
  local sp=$(awk -F'\t' -v s=$1 '$1==s {print $2}' 09_gtdbtk/species.tsv 2>/dev/null)
  case "$sp" in
    Salmonella_*)      echo Salmonella ;;
    Staphylococcus_*)  echo Staphylococcus ;;
    Proteus_*)         echo Proteus ;;
    *)                 echo Other ;;
  esac
}


# ---- 9a, 9b) AMRFinderPlus + SCCmec typing (env amr) -----------------------
# 9a catches acquired genes AND point mutations (gyrA/gyrB/parC in Salmonella,
#    grlA/grlB, graRS, walKR in S. aureus) that ABRicate cannot see.
#    Runs on every sample. --organism (point mutations) is only given for the
#    species AMRFinderPlus supports; the others get the full gene screen.
#    --plus adds stress and virulence genes.
# 9b SCCmec type (mecA cassette), every sample. SCCmec also occurs in
#    coagulase-negative staphylococci; non-staphylococci simply come out mecA-.
mkdir -p 14_amrfinder 15_sccmec
if conda activate amr 2>/dev/null; then
  for s in $ASSEMBLED; do
    org=$(organism_of $s)
    if [ ! -s 14_amrfinder/$s.tsv ]; then
      echo "----- $s: AMRFinderPlus (organism: ${org:-none}) $(date '+%H:%M')"
      orgflag=""; [ -n "$org" ] && orgflag="--organism $org"
      amrfinder -n 03_assembly/$s/contigs.fa $orgflag --plus --name $s \
        --threads $THREADS -o 14_amrfinder/$s.tsv.tmp \
        && mv 14_amrfinder/$s.tsv.tmp 14_amrfinder/$s.tsv \
        || echo "WARNING: AMRFinderPlus failed for $s (did you run 'amrfinder -u'?)"
    fi
    if [ ! -s 15_sccmec/$s.tsv ]; then
      echo "----- $s: SCCmec typing $(date '+%H:%M')"
      staphopia-sccmec --assembly 09_gtdbtk/genomes/$s.fa > 15_sccmec/$s.tsv.tmp \
        && mv 15_sccmec/$s.tsv.tmp 15_sccmec/$s.tsv \
        || echo "WARNING: staphopia-sccmec failed for $s"
    fi
  done
  rm -f 14_amrfinder/*.tmp 15_sccmec/*.tmp
  # all samples in one table
  first=$(ls 14_amrfinder/*.tsv 2>/dev/null | grep -v amrfinder_all | head -n 1)
  if [ -n "$first" ]; then
    { head -n 1 $first; for f in 14_amrfinder/*.tsv; do
        [ "$f" = 14_amrfinder/amrfinder_all.tsv ] || tail -n +2 $f; done; } > 14_amrfinder/amrfinder_all.tsv
  fi
else
  echo "WARNING: conda env 'amr' not found - AMRFinderPlus and SCCmec typing skipped"
  echo "         (see the install note at the top of this script)"
fi


# ---- 9c) Biofilm / regulator genes from the Prokka annotation --------------
# VFDB (step 8) already covers the adhesins and icaADBC. The genes below are
# core chromosomal regulators that VFDB does not contain, so they are looked up
# by gene name in each sample's Prokka .gff (copies like csgA_1 count as csgA).
# "a|b" = alternative names Prokka may use (pfs is called mtnN in UniProt,
# adrA can come out as dgcC). A gene is also counted present if VFDB found it.
# Absent = no gene of that name; for bap/bapA (accessory, often unnamed by
# Prokka) also check the VFDB column before calling them absent.
# Staphylococcus covers S. aureus and the coagulase-negative species: the
# ica operon, bap/bhp, aap and embp (ebh in S. aureus) matter most in CoNS.
# The MSCRAMM adhesins fnbA/fnbB, clfA/clfB, cna and bbp drive the protein-
# mediated (ica-independent) biofilm, so they are listed here as well: VFDB
# finds them in S. aureus, but in the coagulase-negative species the homologues
# are often too divergent for ABRicate's 80% identity cut-off, and there the
# Prokka gene name catches them (fnbA/fnbB are called fnbpA/fnbpB by some
# annotations). Fbe/SdrG, the fibrinogen-binding MSCRAMM of S. epidermidis and
# other CoNS, is listed as a row of its own rather than as an alias.
# The surface-protein machinery and the remaining adhesins are listed too:
#   srtA  sortase A, which anchors every LPXTG MSCRAMM (clfA/B, fnbA/B, cna,
#         sdrC/D/E) to the wall; without it none of them is displayed, so it is
#         the one gene whose absence would explain an adhesin-negative biofilm
#   atl   the major autolysin (atlE in S. epidermidis, atlC in S. caprae),
#         which releases the eDNA of the early biofilm
#   ebpS  elastin-binding protein S, a non-covalently attached surface protein
#   fbp   fibrinogen-binding protein; the name is used for both Efb/Fib and for
#         the FbpA-type proteins, so all four names are searched as one row
#   cbp   collagen-binding protein; in S. aureus the collagen adhesin is cna
#         (its own row above), so this row catches the cbp/cnaB-named CoNS
#         homologues instead
# A row is one gene whatever its name: when Prokka uses one of the aliases the
# row is still reported under the first name in the list.
# Proteus: MR/P, UCA, PMF and ATF fimbriae, swarming regulators, urease, ZapA.
BIOFILM_Salmonella="csgA csgB csgD adrA|dgcC bcsA bcsB bcsC bcsZ ompR rpoS bapA luxS pfs|mtnN"
BIOFILM_Staphylococcus="sarA agrA agrB agrC agrD sigB cidA lrgA icaA icaD icaB icaC icaR bap bhp aap embp|ebh atl|atlE|atlC fnbA|fnbpA fnbB|fnbpB clfA clfB cna bbp fbe|sdrG srtA|srtA1 ebpS fbp|fbpA|fib|efb cbp|cbpA|cnaB"
BIOFILM_Proteus="mrpA ucaA pmfA atfA flhD flhC rsmA rcsB luxS ureC zapA"
BIOFILM_Other="$BIOFILM_Salmonella $BIOFILM_Staphylococcus mrpA ucaA pmfA atfA flhD flhC rsmA rcsB ureC zapA"
mkdir -p 16_biofilm
for s in $ASSEMBLED; do
  org=$(biofilm_group_of $s)
  [ -s 06_annotation/$s/$s.gff ] || continue
  targets=BIOFILM_$org
  # redo a sample if its gene list changed since the last run
  [ -s 16_biofilm/$s.tsv ] && [ "$(cat 16_biofilm/$s.genes 2>/dev/null)" = "${!targets}" ] && continue
  echo "${!targets}" > 16_biofilm/$s.genes
  vf=$(tail -n +2 08_safety/$s/vfdb.tab 2>/dev/null | cut -f6 | sort -u | paste -sd' ')
  awk -F'\t' -v targets="${!targets}" -v vf="$vf" '
    BEGIN { n=split(targets, t, " "); split(vf, v, " "); for (i in v) invf[v[i]]=1 }
    /^##FASTA/ { exit }
    $3=="CDS" {
      g=""; if (match($9, /(^|;)gene=[^;]*/)) { g=substr($9, RSTART, RLENGTH); sub(/.*gene=/, "", g); sub(/_[0-9]+$/, "", g) }
      p=$9; sub(/.*product=/, "", p); sub(/;.*/, "", p)
      lt=$9; sub(/.*locus_tag=/, "", lt); sub(/;.*/, "", lt)
      for (i=1; i<=n; i++) {
        k=split(t[i], al, "|"); hit=0
        for (j=1; j<=k; j++) if (g==al[j]) hit=1
        if ((t[i]=="bap" || t[i]=="bapA") && g=="" && p ~ /[Bb]iofilm.associated/) hit=1
        if (hit) found[i]=found[i] (found[i]=="" ? "" : ",") lt
      }
    }
    END {
      print "gene\tpresent\tprokka_locus_tags\tin_vfdb"
      for (i=1; i<=n; i++) {
        k=split(t[i], al, "|"); name=al[1]; vfhit=0
        for (j=1; j<=k; j++) if (al[j] in invf) vfhit=1
        pres=(found[i]!="" || vfhit) ? 1 : 0
        print name "\t" pres "\t" (found[i]=="" ? "-" : found[i]) "\t" (vfhit ? "yes" : "no")
      }
    }' 06_annotation/$s/$s.gff > 16_biofilm/$s.tsv

  # where each of those genes sits, so step 16 can say whether it is part of the
  # chromosome or came in on a mobile element (srtA, atl and ebpS are expected
  # to be chromosomal; a hit on a plasmid or in a prophage is the interesting case)
  awk -F'\t' -v targets="${!targets}" 'BEGIN { OFS="\t"
      n=split(targets, t, " "); print "gene","contig","start","end","locus_tag" }
    /^##FASTA/ { exit }
    $3=="CDS" {
      g=""; if (match($9, /(^|;)gene=[^;]*/)) { g=substr($9, RSTART, RLENGTH); sub(/.*gene=/, "", g); sub(/_[0-9]+$/, "", g) }
      if (g=="") next
      lt=$9; sub(/.*locus_tag=/, "", lt); sub(/;.*/, "", lt)
      for (i=1; i<=n; i++) {
        k=split(t[i], al, "|")
        for (j=1; j<=k; j++) if (g==al[j]) { print al[1], $1, $4, $5, lt; break }
      }
    }' 06_annotation/$s/$s.gff > 16_biofilm/$s.loci.tsv
done
# one presence/absence matrix per species: rows = samples, columns = genes
rm -f 16_biofilm/biofilm_matrix_*.tsv
for org in Salmonella Staphylococcus Proteus Other; do
  files=$(for s in $ASSEMBLED; do [ "$(biofilm_group_of $s)" = $org ] && [ -s 16_biofilm/$s.tsv ] && echo 16_biofilm/$s.tsv; done)
  [ -z "$files" ] && continue
  { printf "sample\t"; tail -n +2 $(echo $files | cut -d' ' -f1) | cut -f1 | paste -sd'\t'
    for f in $files; do printf "%s\t" $(basename $f .tsv); tail -n +2 $f | cut -f2 | paste -sd'\t'; done
  } > 16_biofilm/biofilm_matrix_$org.tsv
  echo "Biofilm genes, $org (1 = present):"; column -t -s $'\t' 16_biofilm/biofilm_matrix_$org.tsv
done
conda activate gtdbtk


# ---- 10) Closest public strains (env gtdbtk: datasets + skani) -------------
mkdir -p 10_closest/refs
cut -f2,3 09_gtdbtk/species.tsv | sort -u | while IFS=$'\t' read safe ncbi; do
  # a pruned genome set (see KEEP_REFS) is only good for samples already done;
  # if a sample of this species has no top hits yet, download the full set again
  if [ -e 10_closest/refs/$safe/.pruned ]; then
    for s in $(awk -F'\t' -v sp=$safe '$2==sp {print $1}' 09_gtdbtk/species.tsv); do
      if [ ! -s 10_closest/$s/top_hits.tsv ]; then
        echo "$s has no top hits yet - downloading all $ncbi genomes again"
        rm -rf 10_closest/refs/$safe; break
      fi
    done
  fi
  if [ ! -d 10_closest/refs/$safe ]; then
    echo "----- downloading NCBI genomes of $ncbi"
    level=""; [ -n "$ASSEMBLY_LEVEL" ] && level="--assembly-level $ASSEMBLY_LEVEL"
    # download and unzip into a .part folder, renamed only when complete, so a
    # failed download (network, full disk) is retried on the next run
    rm -rf 10_closest/refs/$safe.zip 10_closest/refs/$safe.part
    datasets download genome taxon "$ncbi" --include genome --assembly-source GenBank \
      --mag exclude $level --filename 10_closest/refs/$safe.zip \
      && unzip -q 10_closest/refs/$safe.zip -d 10_closest/refs/$safe.part \
      && mv 10_closest/refs/$safe.part 10_closest/refs/$safe \
      || echo "ERROR: download of $ncbi genomes failed - run the pipeline again (check free disk space)"
    rm -rf 10_closest/refs/$safe.zip 10_closest/refs/$safe.part
    [ -d 10_closest/refs/$safe ] || echo "WARNING: no NCBI genomes for '$ncbi' (GTDB name may differ from NCBI)"
  fi
done

while IFS=$'\t' read s safe ncbi; do
  [ -d 10_closest/refs/$safe ] || continue
  mkdir -p 10_closest/$s
  if [ ! -s 10_closest/$s/top_hits.tsv ]; then
    find 10_closest/refs/$safe -name "*.fna" > 10_closest/$s/ref_list.txt
    [ -s 10_closest/$s/skani.tsv ] || skani dist -q 03_assembly/$s/contigs.fa --rl 10_closest/$s/ref_list.txt \
      -t $THREADS -o 10_closest/$s/skani.tsv
    # accession, ANI, AF reference, AF sample, name, path  (best first)
    tail -n +2 10_closest/$s/skani.tsv | awk -F'\t' -v m=$MIN_AF '$4>=m && $5>=m' | sort -t$'\t' -k3,3nr | head -n $TOP_N \
      | awk -F'\t' '{a=$1; sub(/.*\/data\//,"",a); sub(/\/.*/,"",a);
                     print a"\t"$3"\t"$4"\t"$5"\t"$6"\t"$1}' > 10_closest/$s/top_hits.tsv
  fi
  echo "$s ($ncbi):"; cut -f1-5 10_closest/$s/top_hits.tsv
done < 09_gtdbtk/species.tsv

# every sample's top hits in one table, ready to export as a supplementary table
{ printf "sample\tspecies\taccession\tani\taf_reference\taf_sample\tstrain_name\n"
  while IFS=$'\t' read s safe ncbi; do
    [ -s 10_closest/$s/top_hits.tsv ] || continue
    awk -F'\t' -v s="$s" -v sp="$ncbi" 'BEGIN{OFS="\t"} {print s, sp, $1, $2, $3, $4, $5}' 10_closest/$s/top_hits.tsv
  done < 09_gtdbtk/species.tsv
} > 10_closest/top_hits_all.tsv


# ---- 11-13) SNPs, intrinsic check, strain-specific DNA ---------------------
for s in $(cut -f1 09_gtdbtk/species.tsv); do
  [ -s 10_closest/$s/top_hits.tsv ] || continue
  echo "----- $s: snippy + strain-specific DNA $(date '+%H:%M')"

  # 11 snippy vs each of the top N strains (env snippy)
  conda activate snippy
  cut -f1,6 10_closest/$s/top_hits.tsv | while IFS=$'\t' read acc ref; do
    [ -s 10_closest/$s/snippy_$acc/snps.txt ] && continue
    snippy --outdir 10_closest/$s/snippy_$acc --ref $ref \
      --R1 data/${s}_R1.fastq.gz --R2 data/${s}_R2.fastq.gz --cpus $THREADS --force > /dev/null 2>&1
  done

  # 13 strain-specific DNA
  A=12_accessory/$s; mkdir -p $A
  if [ ! -s $A/contig_uniqueness.tsv ]; then
    cat $(cut -f6 10_closest/$s/top_hits.tsv) > $A/relatives.fna
    minimap2 -cx asm10 -t $THREADS $A/relatives.fna 03_assembly/$s/contigs.fa 2>/dev/null > $A/vs_relatives.paf
    sort -k1,1 -k3,3n $A/vs_relatives.paf | awk 'BEGIN{OFS="\t"}
      function flush(){ if(q!=""){ cov+=e-s; print q,cov } }
      { if($1!=q){ flush(); q=$1; cov=0; s=$3; e=$4; next }
        if($3>e){ cov+=e-s; s=$3; e=$4 } else if($4>e){ e=$4 } }
      END{ flush() }' > $A/aligned.tsv
    seqkit fx2tab -n -l 03_assembly/$s/contigs.fa > $A/contigs.tab
    awk -F'\t' 'BEGIN{OFS="\t"; print "contig","length_bp","read_cov","pct_in_relatives"}
      NR==FNR{ a[$1]=$2; next }
      { split($1,h," "); c=h[1]; cv=$1; sub(/.*cov=/,"",cv); sub(/ .*/,"",cv);
        printf "%s\t%d\t%s\t%.1f\n", c, $2, cv, 100*(c in a ? a[c] : 0)/$2 }' \
      $A/aligned.tsv $A/contigs.tab | sort -t$'\t' -k4,4n > $A/contig_uniqueness.tsv
    awk -F'\t' -v p=$UNIQUE_PCT 'NR>1 && $4<p {print $1}' $A/contig_uniqueness.tsv > $A/unique_ids.txt
    seqkit grep -f $A/unique_ids.txt 03_assembly/$s/contigs.fa > $A/unique_contigs.fa
    awk -F'\t' 'NR==FNR{u[$1]=1; next} /^##FASTA/{exit}
      $3=="CDS" && ($1 in u){ p=$9; sub(/.*product=/,"",p); sub(/;.*/,"",p);
      g=""; if($9~/gene=/){g=$9; sub(/.*gene=/,"",g); sub(/;.*/,"",g)}
      print $1"\t"$4"\t"$5"\t"g"\t"p }' \
      $A/unique_ids.txt 06_annotation/$s/$s.gff > $A/unique_genes.tsv
    rm $A/relatives.fna
  fi

  # 12 CARD on the top N strains, to tell intrinsic from acquired genes (env workshop)
  conda activate workshop
  if [ ! -s 10_closest/$s/card_relatives.tab ]; then
    abricate --db card --quiet $(cut -f6 10_closest/$s/top_hits.tsv) > 10_closest/$s/card_relatives.tab
  fi

  # 12b The same check for the other databases, so step 16 can ask of EVERY gene
  #     (resistance, virulence, replicon) whether the closest public strains of
  #     the same species carry it too. A gene in all of them is part of the
  #     species' core gene set; a gene in none of them was acquired by this
  #     isolate. One ABRicate run per database over the top N genomes, then one
  #     table: db, gene, how many of the relatives have it, how many there are.
  if [ ! -s 10_closest/$s/relatives_genes.tsv ]; then
    nrel=$(cut -f6 10_closest/$s/top_hits.tsv | wc -l)
    for db in resfinder card vfdb plasmidfinder; do
      f=10_closest/$s/${db}_relatives.tab
      [ -s $f ] || abricate --db $db --quiet $(cut -f6 10_closest/$s/top_hits.tsv) > $f
    done
    { printf "db\tgene\tn_relatives_with_gene\tn_relatives\n"
      for db in resfinder card vfdb plasmidfinder; do
        # one line per genome+gene, so a gene in several copies counts once
        tail -n +2 10_closest/$s/${db}_relatives.tab 2>/dev/null \
          | awk -F'\t' '{print $1"\t"$6}' | sort -u \
          | awk -F'\t' -v db=$db -v n=$nrel 'BEGIN{OFS="\t"}
              {c[$2]++} END{for (g in c) print db, g, c[g], n}'
      done; } > 10_closest/$s/relatives_genes.tsv
  fi
done


# ---- 14) One core-SNP tree per species (env snippy) ------------------------
conda activate snippy
for safe in $(cut -f2 09_gtdbtk/species.tsv | sort -u); do
  members=$(awk -F'\t' -v sp=$safe '$2==sp {print $1}' 09_gtdbtk/species.tsv)
  first=$(for s in $members; do [ -s 10_closest/$s/top_hits.tsv ] && echo $s; done | head -n 1)
  [ -z "$first" ] && continue
  T=13_trees/$safe; mkdir -p $T
  [ -s $T/core.aln.treefile ] && continue
  echo "----- tree for $safe $(date '+%H:%M')"
  REF=$(head -n 1 10_closest/$first/top_hits.tsv | cut -f6)
  REFACC=$(head -n 1 10_closest/$first/top_hits.tsv | cut -f1)
  dirs=""
  for s in $members; do
    [ -s 03_assembly/$s/contigs.fa ] || continue
    [ -s $T/$s/snps.aligned.fa ] || snippy --outdir $T/$s --ref $REF \
      --R1 data/${s}_R1.fastq.gz --R2 data/${s}_R2.fastq.gz --cpus $THREADS --force > /dev/null 2>&1
    dirs="$dirs $T/$s"
  done
  for acc in $(cat $(for s in $members; do echo 10_closest/$s/top_hits.tsv; done) 2>/dev/null | cut -f1 | sort -u); do
    [ "$acc" = "$REFACC" ] && continue
    fna=$(ls 10_closest/refs/$safe/ncbi_dataset/data/$acc/*.fna | head -n 1)
    [ -s $T/$acc/snps.aligned.fa ] || snippy --outdir $T/$acc --ref $REF --ctgs $fna \
      --cpus $THREADS --force > /dev/null 2>&1
    dirs="$dirs $T/$acc"
  done
  snippy-core --ref $REF --prefix $T/core $dirs > /dev/null 2>&1
  if [ $(grep -c ">" $T/core.aln) -ge 4 ]; then
    iqtree -s $T/core.aln -m GTR+G -B 1000 -T AUTO --redo --quiet
  else
    echo "Only $(grep -c ">" $T/core.aln) genomes for $safe - too few for a tree"
  fi
done


# ---- 14b) Free disk space: keep only the genomes that were used ------------
# Steps 11-14 only need each sample's top N genomes. The rest of the species
# download is deleted; top_hits.tsv records every accession that was used.
if [ "$KEEP_REFS" != yes ]; then
  for safe in $(cut -f2 09_gtdbtk/species.tsv | sort -u); do
    D=10_closest/refs/$safe/ncbi_dataset/data
    [ -d $D ] && [ ! -e 10_closest/refs/$safe/.pruned ] || continue
    members=$(awk -F'\t' -v sp=$safe '$2==sp {print $1}' 09_gtdbtk/species.tsv)
    # only prune once every sample of the species has its top hits
    done_all=1; for s in $members; do [ -s 10_closest/$s/top_hits.tsv ] || done_all=0; done
    [ $done_all = 1 ] || continue
    keep=$(cat $(for s in $members; do echo 10_closest/$s/top_hits.tsv; done) | cut -f1 | sort -u)
    before=$(du -sh 10_closest/refs/$safe | cut -f1)
    for d in $D/*/; do
      acc=$(basename $d)
      echo "$keep" | grep -qxF "$acc" || rm -rf "$d"
    done
    touch 10_closest/refs/$safe/.pruned
    echo "$safe: kept $(echo "$keep" | wc -l) genomes used as top hits ($before -> $(du -sh 10_closest/refs/$safe | cut -f1))"
  done
fi


# ---- 16) Mobile genetic elements and gene context (env mge) ----------------
# Answers "is this resistance or virulence gene part of the species' core genome,
# or did this isolate acquire it?" by finding the mobile elements in each
# assembly and then placing every gene hit on them.
#
#   16a mob_recon (MOB-suite)  plasmid vs chromosome per contig, replicon,
#                              relaxase, MPF and oriT typing, predicted mobility
#   16b PhiSpy                 prophage regions, from the Prokka GenBank file
#   16c ISEScan                IS elements and transposases (flanking IS = unit
#                              transposon), IntegronFinder (integrons; only the
#                              Gram-negatives are expected to have any), and
#                              CONJscan (conjugation machinery -> ICE candidates)
#   16d mge_context.py         joins the gene hits (ABRicate + AMRFinderPlus)
#                              with those features, with step 13 (is the contig
#                              strain-specific?) and step 12b (do the closest
#                              public strains carry the gene?), and calls each
#                              gene core / acquired / undetermined
#   16e PlasmidFinder at a length and coverage threshold, with a flag on
#       replicon families that do not belong to the isolate's taxon (a short
#       partial Col or Inc hit in a staphylococcus is a database artefact, not
#       an enterobacterial plasmid), so no plasmid claim rests on such a hit.
#
# Needs ONE new environment "mge" (see envs/mge.yml):
#     conda env create -f envs/mge.yml
#     conda activate mge && mob_init          # downloads the MOB-suite database
# Without it the whole step is skipped with a WARNING and the rest still runs.
if [ "$MGE" = yes ] && conda activate mge 2>/dev/null; then
  mkdir -p 17_mge 18_context
  for s in $ASSEMBLED; do
    M=17_mge/$s; mkdir -p $M
    asm=03_assembly/$s/contigs.fa

    # 16a plasmid reconstruction
    if [ ! -s $M/mob/contig_report.txt ]; then
      echo "----- $s: mob_recon $(date '+%H:%M')"
      rm -rf $M/mob
      mob_recon --infile $asm --outdir $M/mob --num_threads $THREADS --force \
        > $M/mob_recon.log 2>&1 \
        || echo "WARNING: mob_recon failed for $s (did you run 'mob_init'?) - see $M/mob_recon.log"
    fi

    # 16b prophages, from the Prokka GenBank file (same contig names as the assembly)
    gbk=$(ls 06_annotation/$s/$s.gbk 06_annotation/$s/$s.gbf 2>/dev/null | head -n 1)
    if [ -n "$gbk" ] && [ ! -e $M/phispy/prophage_coordinates.tsv ]; then
      echo "----- $s: PhiSpy $(date '+%H:%M')"
      rm -rf $M/phispy
      # output_choice 19 = prophage_coordinates.tsv + GenBank + prophage.tsv
      PhiSpy.py "$gbk" -o $M/phispy --output_choice 19 --threads $THREADS \
        > $M/phispy.log 2>&1 \
        || { echo "WARNING: PhiSpy found nothing or failed for $s - see $M/phispy.log"
             mkdir -p $M/phispy; : > $M/phispy/prophage_coordinates.tsv; }
    fi

    # 16c IS elements, integrons, conjugation machinery
    if [ ! -e $M/isescan.tsv ]; then
      echo "----- $s: ISEScan $(date '+%H:%M')"
      rm -rf $M/isescan_raw
      isescan.py --seqfile $asm --output $M/isescan_raw --nthread $THREADS \
        > $M/isescan.log 2>&1
      # ISEScan mirrors the input path inside --output, so find the table
      found=$(find $M/isescan_raw -name '*.tsv' 2>/dev/null | head -n 1)
      if [ -n "$found" ]; then cp "$found" $M/isescan.tsv
      else : > $M/isescan.tsv            # no IS found: empty, not missing
      fi
    fi
    if [ ! -e $M/integrons.tsv ]; then
      echo "----- $s: IntegronFinder $(date '+%H:%M')"
      integron_finder --local-max --cpu $THREADS --outdir $M/if_out \
        "$(readlink -f $asm)" > $M/integron_finder.log 2>&1 \
        || echo "WARNING: IntegronFinder failed for $s - see $M/integron_finder.log"
      found=$(find $M/if_out -name '*.integrons' 2>/dev/null | head -n 1)
      if [ -n "$found" ]; then cp "$found" $M/integrons.tsv
      else : > $M/integrons.tsv
      fi
    fi
    if [ "$CONJSCAN" = yes ] && [ ! -e $M/conjscan.tsv ]; then
      echo "----- $s: CONJscan $(date '+%H:%M')"
      faa=06_annotation/$s/$s.faa
      if [ -s "$faa" ]; then
        rm -rf $M/conjscan_raw
        macsyfinder --models CONJScan/Plasmids all --sequence-db "$faa" \
          --db-type ordered_replicon --replicon-topology linear \
          --worker $THREADS -o $M/conjscan_raw > $M/conjscan.log 2>&1
        found=$(find $M/conjscan_raw -name 'best_solution.tsv' 2>/dev/null | head -n 1)
        if [ -n "$found" ]; then cp "$found" $M/conjscan.tsv
        else : > $M/conjscan.tsv
        fi
      else : > $M/conjscan.tsv
      fi
    fi

    # 16e PlasmidFinder with a threshold, and the taxon flag (env workshop)
    if [ ! -s $M/plasmidfinder_strict.tab ]; then
      conda activate workshop
      abricate --db plasmidfinder --minid $PF_MINID --mincov $PF_MINCOV --quiet \
        $asm > $M/plasmidfinder_strict.tab 2>/dev/null \
        || : > $M/plasmidfinder_strict.tab
      conda activate mge
    fi
  done

  # 16d one context table and one call table per sample, then both pooled
  for s in $ASSEMBLED; do
    sp=$(awk -F'\t' -v s=$s '$1==s {print $3}' 09_gtdbtk/species.tsv)
    args=""
    for db in resfinder card vfdb plasmidfinder vfdb_full; do
      [ -s 08_safety/$s/$db.tab ] && args="$args --abricate $db=08_safety/$s/$db.tab"
    done
    [ -s 14_amrfinder/$s.tsv ]              && args="$args --amrfinder 14_amrfinder/$s.tsv"
    [ -s 17_mge/$s/mob/contig_report.txt ]  && args="$args --mob-contig-report 17_mge/$s/mob/contig_report.txt"
    [ -e 17_mge/$s/phispy/prophage_coordinates.tsv ] && args="$args --phispy 17_mge/$s/phispy/prophage_coordinates.tsv"
    [ -e 17_mge/$s/isescan.tsv ]            && args="$args --isescan 17_mge/$s/isescan.tsv"
    [ -e 17_mge/$s/integrons.tsv ]          && args="$args --integrons 17_mge/$s/integrons.tsv"
    [ -e 17_mge/$s/conjscan.tsv ]           && args="$args --conjscan 17_mge/$s/conjscan.tsv"
    [ -s 12_accessory/$s/contig_uniqueness.tsv ] && args="$args --contig-uniqueness 12_accessory/$s/contig_uniqueness.tsv"
    [ -s 10_closest/$s/relatives_genes.tsv ]     && args="$args --relatives-genes 10_closest/$s/relatives_genes.tsv"
    [ -s 15_sccmec/$s.tsv ]                 && args="$args --sccmec 15_sccmec/$s.tsv"
    [ -s 16_biofilm/$s.loci.tsv ]           && args="$args --gene-table BIOFILM=16_biofilm/$s.loci.tsv"
    python3 "$SCRIPT_DIR/mge_context.py" --sample $s --species "${sp:-}" $args \
      --flank-kb $FLANK_KB --unique-pct $UNIQUE_PCT --short-contig-bp $SHORT_CONTIG_BP \
      --core-pct $CORE_PCT \
      --out-hits 18_context/${s}_gene_context.tsv \
      --out-calls 18_context/${s}_calls.tsv \
      || echo "WARNING: mge_context.py failed for $s"
  done
  for f in gene_context calls; do
    # only the per-sample tables: all_${f}.tsv matches the same pattern, and
    # reading it while writing it would grow it without end
    per_sample=$(for g in 18_context/*_${f}.tsv; do
      [ "$g" = "18_context/all_${f}.tsv" ] || [ ! -e "$g" ] || echo "$g"; done)
    [ -n "$per_sample" ] || continue
    { head -n 1 $(echo "$per_sample" | head -n 1)
      for g in $per_sample; do tail -n +2 $g; done; } > 18_context/all_${f}.tsv.tmp \
      && mv 18_context/all_${f}.tsv.tmp 18_context/all_${f}.tsv
  done
  # the headline numbers, per isolate
  if [ -s 18_context/all_calls.tsv ]; then
    echo
    echo "AMR and virulence genes by origin (step 16):"
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
      $h["gene_type"]!="REPLICON" {n[$h["sample"]"\t"$h["call"]]++}
      END{for (k in n) print k"\t"n[k]}' \
      18_context/all_calls.tsv | sort | column -t -s $'\t'
  fi
else
  if [ "$MGE" = yes ]; then
    echo "WARNING: conda env 'mge' not found - step 16 (mobile elements) skipped"
    echo "         create it with: conda env create -f envs/mge.yml && conda activate mge && mob_init"
  else
    echo "step 16 (mobile elements) switched off (MGE=$MGE)"
  fi
fi


# ---- 15) Summary table ------------------------------------------------------
mkdir -p results
S=results/summary.tsv
printf "sample\tcontigs\tassembly_bp\tgtdb_species\tani_to_species_rep\tclosest_strain\tclosest_ani\tclosest_af_sample\tsnps_to_closest\tresfinder_genes\tcard_genes\tcard_genes_also_in_relatives\tvfdb_genes\tstrain_specific_bp\tplasmid_replicons\tamrfinder_organism\tamrfinder_amr_genes\tamrfinder_point_mutations\tsccmec_type\tbiofilm_genes_present\tbiofilm_genes_absent\tplasmid_replicons_strict\tplasmid_contigs_bp\tprophages\tintegrons\tis_elements\tacquired_amr_genes\tcore_amr_genes\tacquired_virulence_genes\tacquired_biofilm_genes\tundetermined_genes\n" > $S
for s in $SAMPLES; do
  c=03_assembly/$s/contigs.fa
  ncontig=$( [ -s $c ] && grep -c ">" $c || echo NA)
  bp=$( [ -s $c ] && grep -v ">" $c | tr -d '\n' | wc -c || echo NA)
  sp=$(awk -F'\t' -v s=$s '$1==s {print $3}' 09_gtdbtk/species.tsv); [ -z "$sp" ] && sp=NA
  rep_ani=$(awk -F'\t' -v s=$s 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $1==s {print $h["closest_genome_ani"]}' $GTDB 2>/dev/null)
  top=10_closest/$s/top_hits.tsv
  if [ -s $top ]; then
    read acc ani afr afq rest < <(head -n 1 $top)
    snps=$(grep "Variant-SNP" 10_closest/$s/snippy_$acc/snps.txt 2>/dev/null | cut -f2)
  else acc=NA; ani=NA; afq=NA; snps=""; fi
  genes () { tail -n +2 08_safety/$s/$1.tab 2>/dev/null | cut -f6 | sort -u | paste -sd, ; }
  res=$(genes resfinder); card=$(genes card); vf=$(genes vfdb)
  shared=""
  for g in $(echo $card | tr ',' ' '); do
    grep -qP "\t$g\t" 10_closest/$s/card_relatives.tab 2>/dev/null && shared="$shared,$g"
  done
  ubp=$(awk -F'\t' -v p=$UNIQUE_PCT 'NR>1 && $4<p {t+=$2} END{print t+0}' 12_accessory/$s/contig_uniqueness.tsv 2>/dev/null)
  # new columns: PlasmidFinder, AMRFinderPlus, SCCmec, biofilm screen
  plas=$(genes plasmidfinder)
  org=$(organism_of $s)
  amr=NA; pm=NA
  if [ -s 14_amrfinder/$s.tsv ]; then
    # columns found by header name (works with AMRFinderPlus v3 and v4)
    amrcol () { awk -F'\t' -v want=$1 'NR==1 { for (i=1;i<=NF;i++) { h=tolower($i)
          if (h ~ /symbol/) g=i; if (h=="type" || h=="element type") ty=i
          if (h=="subtype" || h=="element subtype") st=i }; next }
        $ty=="AMR" && ((want=="point") == ($st ~ /^POINT/)) { print $g }' 14_amrfinder/$s.tsv | sort -u | paste -sd, ; }
    amr=$(amrcol gene); pm=$(amrcol point); amr=${amr:--}; pm=${pm:--}
  fi
  scc=NA
  if [ -s 15_sccmec/$s.tsv ]; then
    # True/False table: one column per SCCmec type plus a mecA column
    scc=$(awk -F'\t' 'NR==1 { for (i=2;i<=NF;i++) h[i]=$i; next }
      NR==2 { for (i=2;i<=NF;i++) if ($i ~ /^[Tt]rue$/) { if (tolower(h[i])=="meca") m=1; else t=t (t==""?"":",") h[i] }
              if (t=="") t=(m ? "untypeable_mecA+" : "none(mecA-)"); print t }' 15_sccmec/$s.tsv)
  fi
  bpres=NA; babs=NA
  if [ -s 16_biofilm/$s.tsv ]; then
    bpres=$(awk -F'\t' 'NR>1 && $2==1 {print $1}' 16_biofilm/$s.tsv | paste -sd,)
    babs=$(awk -F'\t' 'NR>1 && $2==0 {print $1}' 16_biofilm/$s.tsv | paste -sd,)
  fi
  # step 16: mobile elements and the core/acquired call
  plas_s=NA; plas_bp=NA; nproph=NA; ninteg=NA; nis=NA
  acq=NA; core=NA; acqvf=NA; acqbf=NA; undet=NA
  M=17_mge/$s
  [ -e $M/plasmidfinder_strict.tab ] && plas_s=$(tail -n +2 $M/plasmidfinder_strict.tab 2>/dev/null | cut -f6 | sort -u | paste -sd, )
  [ -s $M/mob/contig_report.txt ] && plas_bp=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
      $h["molecule_type"]=="plasmid" {t+=$h["size"]} END{print t+0}' $M/mob/contig_report.txt)
  [ -e $M/phispy/prophage_coordinates.tsv ] && nproph=$(grep -cv '^$' $M/phispy/prophage_coordinates.tsv 2>/dev/null || echo 0)
  [ -e $M/integrons.tsv ] && ninteg=$(awk -F'\t' 'NR>1 && $1!="" {print $1}' $M/integrons.tsv 2>/dev/null | sort -u | wc -l)
  [ -e $M/isescan.tsv ] && nis=$(tail -n +2 $M/isescan.tsv 2>/dev/null | grep -c . || echo 0)
  C=18_context/${s}_calls.tsv
  if [ -s $C ]; then
    callgenes () { awk -F'\t' -v t="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
        $h["gene_type"]~t && $h["call"]==c {print $h["gene"]}' $C | sort -u | paste -sd, ; }
    acq=$(callgenes '^(AMR|STRESS)$' acquired)
    core=$(callgenes '^(AMR|STRESS)$' core)
    acqvf=$(callgenes '^VIRULENCE$' acquired)
    acqbf=$(callgenes '^BIOFILM$' acquired)
    undet=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
        $h["gene_type"]~/^(AMR|STRESS|VIRULENCE)$/ && $h["call"]=="undetermined" {print $h["gene"]}' $C | sort -u | paste -sd, )
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    $s $ncontig $bp "$sp" "${rep_ani:-NA}" $acc $ani $afq "${snps:-NA}" \
    "${res:--}" "${card:--}" "${shared#,}" "${vf:--}" "${ubp:-NA}" \
    "${plas:--}" "${org:-none}" "$amr" "$pm" "${scc:-NA}" "${bpres:--}" "${babs:--}" \
    "${plas_s:--}" "${plas_bp:-NA}" "${nproph:-NA}" "${ninteg:-NA}" "${nis:-NA}" \
    "${acq:--}" "${core:--}" "${acqvf:--}" "${acqbf:--}" "${undet:--}" >> $S
done

echo
column -t -s $'\t' $S
echo "===== pipeline finished $(date) ====="
echo "Main results: $OUT/results/summary.tsv"
