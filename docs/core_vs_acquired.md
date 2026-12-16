# Are the resistance and virulence genes core or acquired? (step 16)

Step 16 answers that question for every gene the screens report, by finding the
mobile genetic elements (MGEs) in each assembly and then asking, for each gene,
which element it sits on and whether the closest public strains of the same
species carry it too.

## How to run it

```bash
conda env create -f envs/mge.yml
conda activate mge
mob_init                       # MOB-suite database, a few GB, needs internet
macsydata install CONJScan     # only if CONJSCAN=yes (the default)
conda deactivate

# then the usual command; step 16 is resumable like every other step
READS_DIR=reads OUT=~/pathogen_meat_rerun/out bash pathogen_pipeline.sh
```

Step 16 needs steps 6 (Prokka), 8 (ABRicate), 9a/9b (AMRFinderPlus, SCCmec) and
10-13 (closest strains, strain-specific contigs) to have run, so on an existing
output folder just run the pipeline again: everything before step 16 is skipped
and only the new step runs. `MGE=no` switches it off; without the `mge`
environment it is skipped with a warning.

## What it runs

| Element | Tool | Output |
|---|---|---|
| Plasmids: contig by contig, with replicon, relaxase, MPF and *oriT* typing and predicted mobility | MOB-suite `mob_recon` | `17_mge/SAMPLE/mob/contig_report.txt` |
| Prophages | PhiSpy, on the Prokka GenBank file | `17_mge/SAMPLE/phispy/prophage_coordinates.tsv` |
| IS elements and transposases | ISEScan | `17_mge/SAMPLE/isescan.tsv` |
| Integrons (class 1 and others) | IntegronFinder | `17_mge/SAMPLE/integrons.tsv` |
| Conjugation machinery (ICE and conjugative plasmid candidates) | CONJscan / MacSyFinder | `17_mge/SAMPLE/conjscan.tsv` |
| SCCmec | staphopia-sccmec (step 9b) | `15_sccmec/SAMPLE.tsv` |
| Replicons at a strict threshold | ABRicate PlasmidFinder, `--minid 95 --mincov 80` | `17_mge/SAMPLE/plasmidfinder_strict.tab` |

## What it produces

The genes step 9c finds by name in the Prokka annotation — the biofilm
regulators, the *ica* operon and the adhesins, including *srtA*, *atl*, *ebpS*,
*fbp* and *cbp* — are in no ABRicate database, so step 12b cannot check them
gene by gene against the relatives. For those the DNA around the gene decides:
on a long chromosomal contig that aligns at least `CORE_PCT` (90%) to the
closest relatives the gene is called core at moderate confidence, and anything
on a plasmid, in a prophage or on a strain-specific contig is called acquired as
usual.

- `18_context/SAMPLE_gene_context.tsv` — one row per gene hit: contig, position,
  contig length, distance to the contig end, plasmid or chromosome, plasmid
  cluster and replicon, relaxase, MPF type, *oriT*, predicted mobility, nearest
  plasmid in the MOB-suite database, prophage, integron, nearest IS and how far
  away it is, conjugative system, SCCmec, how much of the contig is found in the
  closest relatives, how many relatives carry the gene, and the call.
- `18_context/SAMPLE_calls.tsv` — one row per gene: the call, the confidence,
  the element, and the evidence in words.
- `18_context/all_gene_context.tsv`, `18_context/all_calls.tsv` — all isolates.
- New columns in `results/summary.tsv`: `plasmid_replicons_strict`,
  `plasmid_contigs_bp`, `prophages`, `integrons`, `is_elements`,
  `acquired_amr_genes`, `core_amr_genes`, `acquired_virulence_genes`,
  `undetermined_genes`.

## How a gene is called

A gene is **acquired, high confidence** when any of these is true:

- its contig is called a plasmid by `mob_recon`;
- it lies inside a prophage (PhiSpy);
- it lies inside an integron (IntegronFinder);
- it is a *mec* gene and staphopia-sccmec types an SCCmec;
- a complete IS element lies within `FLANK_KB` (10 kb by default) of it, or
  overlaps it — the configuration of a unit or composite transposon.

**Acquired, moderate confidence** means no element marker, but the gene sits on a
contig that is strain-specific by step 13 (less than `UNIQUE_PCT` of it aligns to
the closest relatives), or none of the closest relatives carries the gene.

**Core, high confidence** means the contig is called chromosome, every one of the
closest relatives carries the gene, no MGE marker is on it, and the contig is
long enough (`SHORT_CONTIG_BP`, 20 kb by default) for that to mean something.
AMRFinderPlus point mutations are always called core: they are changes in a
chromosomal gene, not acquired DNA.

**Undetermined** means the evidence does not decide it, usually a short contig or
a gene close to a contig end.

A replicon from a family that does not occur in the isolate's taxon — a Col or
Inc replicon in a staphylococcus — is flagged `implausible_for_taxon`, and called
`likely_false_positive` when `mob_recon` does not call its contig a plasmid. The
Col and Inc rep regions in PlasmidFinder are a few hundred bp long and ABRicate's
default coverage threshold is 0%, so a short partial hit passes the step 8
screen. **The Col(pHAD28), Col440II and IncR calls on IPB4, IPB5 and IPB8 in the
2025 run are of exactly this kind and must not go into the paper as
enterobacterial plasmids until step 16 confirms them.** The strict PlasmidFinder
table (95% identity, 80% coverage) is the one to cite.

## Limitations, which belong in the methods

- These are short-read draft assemblies. Contigs break at repeats, and IS
  elements and the ends of plasmids are exactly where they break, so a plasmid
  is usually several contigs and a plasmid gene can end up on a contig
  `mob_recon` cannot assign. Every call rests on contig-level evidence, which is
  why the output reports contig length and the distance to the contig end: a
  gene 500 bp from the end of a 3 kb contig is not placed, whatever the call says.
- A plasmid-versus-chromosome call that matters for a conclusion in the paper
  should be confirmed by long reads (ONT or PacBio, which close the plasmids),
  or by plasmid extraction and S1-PFGE/Southern.
- MOB-suite's replicon and cluster database is richest for Enterobacterales;
  staphylococcal plasmids are represented but typing is coarser.
- PhiSpy was trained on complete genomes. On a fragmented assembly it both misses
  prophages and splits them, so a negative prophage result is weak evidence.
- Integrons are expected only in the Gram-negatives. Finding none in a
  staphylococcus is the expected result, not a failed run.
- ICE calls are indirect: a relaxase and an MPF system on a contig that
  `mob_recon` calls chromosome is an ICE candidate, which still needs the element
  boundaries (*att* sites) to be called an ICE.
- "In all of the closest relatives" depends on which genomes NCBI held on the day
  of the run and on `TOP_N` (3 by default). For a core/acquired statement in the
  paper, raise `TOP_N` to 10 or more so that the comparison is to a population
  rather than to three genomes.

## What the 2025 results lead us to expect

This table is what the literature predicts for the genes already reported in
`figures/tables/Table1_isolate_summary.tsv`. It is a prediction to check against
`18_context/all_calls.tsv`, not a result; where step 16 disagrees, step 16 wins.

| Gene | Isolates | Expected element | Expected call |
|---|---|---|---|
| *blaZ*, *blaI*, *blaR1* | IPB4, IPB6, IPB7, IPB47 | Tn*552*, usually on a pI258-family plasmid | acquired |
| *mecA*, *mecI*, *mecR1* | IPB48 | SCC*mec* (often non-typeable in CoNS) | acquired |
| *aac(6')-Ie/aph(2'')-Ia* | IPB47 | Tn*4001*, IS*256*-flanked | acquired |
| *tet(K)* | IPB47 | pT181-family rolling-circle plasmid | acquired |
| *dfrS1* (*dfrA*) | IPB47 | Tn*4003* on a pSK1-family plasmid | acquired |
| *msr(A)*, *mph(C)* | IPB3, IPB6, IPB7, IPB47, IPB48 | small CoNS plasmid, the two often linked | acquired, but check: if the relatives all carry it, it is common in the species rather than recently acquired |
| *fusB* | IPB3 | plasmid or transposon | acquired |
| *fusF* | IPB3 | chromosomal, the intrinsic *S. cohnii* determinant | core |
| *qacA*, *qacR*, *qacB*, *qacC* | IPB3, IPB47, IPB48 | pSK1/pSK89-family plasmids, *qacC* often IS*257*-linked | acquired |
| *ars* operon, *cadD* | IPB3, IPB4, IPB6, IPB7, IPB47 | pI258-type plasmid, but chromosomal copies exist | mixed; the call per isolate is the point |
| *lmrS* | IPB4, IPB5, IPB8 | chromosomal efflux pump | core |
| *ncrA* | IPB8 | plasmid or SCC element | acquired |
| *tet(J)*, *catA4* | IPB1, IPB2 | in *P. mirabilis* often chromosomal, in a genomic island or integron (PGI/SGI1-like) | to be decided by the integron and island evidence; chromosomal does not mean core here |
| *terZ*, *terD* | IPB1, IPB2 | chromosomal tellurite operon | core |
| *glpT*, *murA* changes | IPB4, IPB5, IPB8 | chromosomal point mutations | core |
| *seb* | IPB4 | SaPI or prophage | acquired |
| *sek*, *seq* | IPB4 | φSa3 prophage, with the immune-evasion cluster | acquired |
| *sey*, *sel26* | IPB4, IPB5, IPB8 | enterotoxin-like, lineage-specific locus | to be decided |
| *selX* | IPB4 | chromosomal, present in nearly all *S. aureus* | core |
| *scn*, *chp*, *sak* | *S. aureus* isolates, if present | φSa3 prophage | acquired |
| capsule, *isd*, haemolysins, *clfA/B*, *fnbA/B*, *spa*, *ica* operon | *S. aureus* isolates | chromosome | core |
| *srtA*, *atl*/*atlE*, *ebpS* | all staphylococci | chromosome | core |
| *fbp* (Efb/Fib, FbpA-type), *cbp* (collagen-binding) | staphylococci, where present | *fbp*/*efb* is chromosomal in *S. aureus*; a plasmid or prophage hit in a CoNS would be the interesting result | to be decided |
| Col(pHAD28), Col440II, IncR | IPB4, IPB5, IPB8 | none: short partial hits to Enterobacterales rep regions | likely false positive |

A useful cross-check that needs no new tool: *S. warneri* IPB6, IPB7 and IPB47
and *S. cohnii* IPB3 came from the same sampling, and
`figures/tables/TableS3_jaccard_similarity.tsv` already shows how much of their
gene content they share. If the same resistance genes sit on the same plasmid
cluster in isolates that are otherwise unrelated, that is horizontal transfer
within the sampled meat, which is the finding worth making in the paper.
