#!/usr/bin/env bash
# ============================================================================
#  Download the raw reads of a BioProject from NCBI SRA, in the folder layout
#  the pipeline expects: one folder per isolate, named after the SRA library
#  (e.g. IPB1), holding IPB1_R1.fastq.gz and IPB1_R2.fastq.gz.
#
#  Usage:   conda activate sra
#           bash fetch_sra_reads.sh PRJNA1571801 ~/pathogen_meat_rerun/reads
#
#  Needs sra-tools, entrez-direct and pigz (see envs/sra.yml).
#  Re-running is safe: isolates that already have both read files are skipped.
# ============================================================================
set -euo pipefail
PROJECT=${1:-PRJNA1571801}
DEST=${2:-reads}
THREADS=${THREADS:-8}

for tool in esearch efetch prefetch fasterq-dump vdb-validate pigz; do
  command -v $tool > /dev/null || { echo "ERROR: $tool not found - run 'conda activate sra' first (see envs/sra.yml)"; exit 1; }
done
mkdir -p "$DEST" && cd "$DEST"

echo "----- looking up the runs of $PROJECT"
esearch -db sra -query "$PROJECT" | efetch -format runinfo | grep -v '^$' > runinfo.csv || true
# keep: Run, LibraryName, SampleName, LibraryLayout, spots (columns found by header name)
awk -F',' 'NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
  $1 != "Run" { lib=$h["LibraryName"]; if (lib=="") lib=$h["SampleName"]
                print $h["Run"]"\t"lib"\t"$h["LibraryLayout"]"\t"$h["spots"] }' runinfo.csv > runs.tsv
if [ ! -s runs.tsv ]; then
  echo "No public runs found for $PROJECT yet."
  echo "The submission may still be processing, or the runs are private until their release date."
  exit 2
fi
echo "Runs found ($(wc -l < runs.tsv)):"; column -t runs.tsv
dups=$(cut -f2 runs.tsv | sort | uniq -d)
[ -n "$dups" ] && echo "WARNING: more than one run for: $dups - only the first is used"

while IFS=$'\t' read run lib layout spots; do
  s=${lib//[^A-Za-z0-9._-]/_}          # folder-safe sample name
  if [ -s $s/${s}_R1.fastq.gz ] && [ -s $s/${s}_R2.fastq.gz ]; then echo "$s: already downloaded"; continue; fi
  [ "$layout" = PAIRED ] || { echo "WARNING: $run ($s) is $layout, not PAIRED - skipped"; continue; }
  echo "----- $s ($run, $spots read pairs) $(date '+%H:%M')"
  mkdir -p $s tmp
  prefetch $run --max-size 100G -O tmp
  vdb-validate tmp/$run
  fasterq-dump tmp/$run --split-files --threads $THREADS -O tmp/$run.fq -t tmp
  pigz -p $THREADS -c tmp/$run.fq/${run}_1.fastq > $s/${s}_R1.fastq.gz.part && mv $s/${s}_R1.fastq.gz.part $s/${s}_R1.fastq.gz
  pigz -p $THREADS -c tmp/$run.fq/${run}_2.fastq > $s/${s}_R2.fastq.gz.part && mv $s/${s}_R2.fastq.gz.part $s/${s}_R2.fastq.gz
  rm -rf tmp/$run tmp/$run.fq
  echo "$run" > $s/SRA_run.txt
done < <(sort -t$'\t' -k2,2 -u runs.tsv)
rm -rf tmp
echo "===== done: reads in $(pwd)"
ls -d */
