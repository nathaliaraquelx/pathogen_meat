#!/usr/bin/env bash
# ============================================================================
#  Compare the key results of two pipeline runs, e.g. the original analysis
#  and a re-run from the public SRA reads.
#
#  Usage:   bash compare_runs.sh ~/pathogen_meat ~/pathogen_meat_rerun/out
#
#  Prints, for each check, "same" or the differences, and writes every
#  differing cell of results/summary.tsv to NEW/results/compare_vs_original.tsv
#
#  Expected differences: columns from step 10-13 (closest strain, ANI, SNPs,
#  CARD in relatives, strain-specific bp) depend on which genomes NCBI holds on
#  the day of the run, and AMRFinderPlus/ABRicate calls can change with their
#  database version (see versions/versions.txt in each run).
# ============================================================================
ORIG=${1:?usage: compare_runs.sh ORIGINAL_OUT NEW_OUT}
NEW=${2:?usage: compare_runs.sh ORIGINAL_OUT NEW_OUT}

check () {   # check "label" relative/path [sort]
  local label=$1 f=$2
  printf "%-38s " "$label"
  if [ ! -s "$ORIG/$f" ] || [ ! -s "$NEW/$f" ]; then echo "MISSING in $( [ -s "$ORIG/$f" ] && echo new || echo original ) run ($f)"; return; fi
  if diff -q <(sort "$ORIG/$f") <(sort "$NEW/$f") > /dev/null; then echo same
  else echo DIFFERENT; diff <(sort "$ORIG/$f") <(sort "$NEW/$f") | grep '^[<>]' | sed 's/^</  original:/; s/^>/  re-run:  /' | head -n 40; fi
}

echo "===== $ORIG  vs  $NEW"
check "Read counts (seqkit)"            01_qc/read_stats.tsv
check "GTDB-Tk species"                 09_gtdbtk/species.tsv
check "MLST"                            07_species/mlst_summary.tab
# QUAST: one line per sample and metric, so a different sample order is not a difference
quast_long () { awk -F'\t' 'NR==1 { for (i=2;i<=NF;i++) h[i]=$i; next } { for (i=2;i<=NF;i++) print h[i]"\t"$1"\t"$i }' "$1" | sort; }
printf "%-38s " "QUAST assembly report"
if [ -s $ORIG/05_quast/report.tsv ] && [ -s $NEW/05_quast/report.tsv ]; then
  d=$(diff <(quast_long $ORIG/05_quast/report.tsv) <(quast_long $NEW/05_quast/report.tsv) | grep '^[<>]')
  [ -z "$d" ] && echo same || { echo DIFFERENT; echo "$d" | sed 's/^</  original:/; s/^>/  re-run:  /' | head -n 40; }
else echo "MISSING (05_quast/report.tsv)"; fi
for db in resfinder card vfdb plasmidfinder; do
  check "ABRicate $db"                  08_safety/${db}_summary.tab
done

# AMRFinderPlus: compare the set of (sample, gene symbol) per run
amr_set () { awk -F'\t' 'NR==1 { for (i=1;i<=NF;i++) if (tolower($i) ~ /symbol/) g=i; next } { print $1"\t"$g }' "$1" | sort -u; }
printf "%-38s " "AMRFinderPlus genes"
if [ -s $ORIG/14_amrfinder/amrfinder_all.tsv ] && [ -s $NEW/14_amrfinder/amrfinder_all.tsv ]; then
  d=$(diff <(amr_set $ORIG/14_amrfinder/amrfinder_all.tsv) <(amr_set $NEW/14_amrfinder/amrfinder_all.tsv) | grep '^[<>]')
  [ -z "$d" ] && echo same || { echo DIFFERENT; echo "$d" | sed 's/^</  original:/; s/^>/  re-run:  /'; }
else echo "MISSING (amrfinder_all.tsv)"; fi

# summary.tsv cell by cell
S=results/summary.tsv
echo
if [ -s $ORIG/$S ] && [ -s $NEW/$S ]; then
  mkdir -p $NEW/results
  awk -F'\t' 'BEGIN{OFS="\t"; print "sample","column","original","rerun","note"}
    FNR==1 { for (i=1;i<=NF;i++) col[FILENAME==ARGV[1], i]=$i; next }
    NR==FNR { for (i=2;i<=NF;i++) o[$1, col[1,i]]=$i; seen[$1]=1; next }
    { for (i=2;i<=NF;i++) { c=col[0,i]
        if (!(($1, c) in o)) { print $1, c, "(absent)", $i, ""; continue }
        if (o[$1, c] != $i) {
          note = (c ~ /closest|snps|relatives|strain_specific/) ? "depends on NCBI genomes on run day" : ""
          print $1, c, o[$1, c], $i, note } }
      delete seen[$1] }
    END { for (s in seen) print s, "(whole row)", "present", "(absent)", "" }' \
    $ORIG/$S $NEW/$S > $NEW/results/compare_vs_original.tsv
  n=$(( $(wc -l < $NEW/results/compare_vs_original.tsv) - 1 ))
  if [ $n -eq 0 ]; then echo "summary.tsv: every cell is the same"
  else
    echo "summary.tsv: $n differing cells (saved in $NEW/results/compare_vs_original.tsv):"
    column -t -s $'\t' $NEW/results/compare_vs_original.tsv | cut -c1-200
  fi
else echo "summary.tsv: MISSING in one of the runs"; fi

if [ -s $ORIG/versions/versions.txt ]; then
  echo; echo "Version differences:"; diff $ORIG/versions/versions.txt $NEW/versions/versions.txt | grep -v date
else
  echo; echo "(The original run has no versions/versions.txt; compare tool versions by hand if something differs.)"
fi
