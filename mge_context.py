#!/usr/bin/env python3
"""Place every AMR, stress and virulence gene of one isolate in its mobile-element
context and call it core (chromosomal, shared with the closest relatives) or
acquired (on a plasmid, prophage, integron, SCCmec, ICE or other accessory DNA).

Called by pathogen_pipeline.sh step 16d, once per sample. Standard library only.

Inputs are the files the pipeline already writes:
  - ABRicate tables      (resfinder, card, vfdb, plasmidfinder, vfdb_full)
  - AMRFinderPlus table  (acquired genes, stress genes and point mutations)
  - MOB-suite mob_recon  contig_report.txt (+ mge.report.txt when present)
  - PhiSpy               prophage_coordinates.tsv
  - ISEScan              *.fna.tsv
  - IntegronFinder       *.integrons
  - CONJscan/macsyfinder best_solution.tsv (optional)
  - step 13              contig_uniqueness.tsv (fraction of each contig found in relatives)
  - step 12              relatives_genes.tsv  (how many relatives carry each gene)
  - step 9b              staphopia-sccmec table

Outputs
  --out-hits   one row per gene hit, with the full context
  --out-calls  one row per gene, with the call, the confidence and the evidence
"""

import argparse
import csv
import os
import re
import sys

# ---------------------------------------------------------------------------
# Replicon families and the hosts they come from. PlasmidFinder's Gram-positive
# set and its Enterobacterales set are separate databases searched together, and
# the Col/Inc rep regions are short (a few hundred bp), so a short, partial Col
# or Inc hit in a staphylococcus is almost always a false positive rather than a
# plasmid from another order. Replicons are flagged, never dropped.
GRAM_POSITIVE_REP = re.compile(r"^(rep|Rep|Inc18|repUS|SAP)", re.I)
ENTEROBACTERALES_REP = re.compile(r"^(Col|Inc|p0111|FIA|FIB|FII|IncR|Q1|Q2|X[1-9]|Y)", re.I)
GRAM_POSITIVE_GENERA = (
    "Staphylococcus", "Streptococcus", "Enterococcus", "Lactobacillus",
    "Listeria", "Bacillus", "Clostridium", "Mammaliicoccus",
)


def rep_plausible(rep_name, species):
    """plausible | implausible_for_taxon | unknown, for a replicon in this species."""
    genus = (species or "").split()[0] if species else ""
    if not genus:
        return "unknown"
    gram_pos = genus in GRAM_POSITIVE_GENERA
    if GRAM_POSITIVE_REP.match(rep_name):
        return "plausible" if gram_pos else "unknown"
    if ENTEROBACTERALES_REP.match(rep_name):
        return "implausible_for_taxon" if gram_pos else "plausible"
    return "unknown"


# ---------------------------------------------------------------------------
# small helpers

def read_tsv(path, comment=None):
    """Rows of a tab-separated file as dicts, keyed by the header line.

    Leading '#' on the header is stripped (ABRicate, IntegronFinder). Lines
    starting with `comment` before the header are skipped (IntegronFinder writes
    a version line first).
    """
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open(path, newline="") as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    if comment:
        lines = [ln for ln in lines if not ln.startswith(comment)]
    if not lines:
        return []
    header = [h.strip().lstrip("#").strip() for h in lines[0].split("\t")]
    out = []
    for ln in lines[1:]:
        cells = ln.split("\t")
        if len(cells) < 2:
            continue
        cells += [""] * (len(header) - len(cells))
        out.append(dict(zip(header, cells)))
    return out


def pick(row, *wanted):
    """First value whose column name matches one of `wanted` (case-insensitive,
    non-alphanumerics ignored), so AMRFinderPlus v3 and v4 headers both work."""
    norm = {re.sub(r"[^a-z0-9]", "", k.lower()): v for k, v in row.items()}
    for w in wanted:
        key = re.sub(r"[^a-z0-9]", "", w.lower())
        if key in norm and norm[key] != "":
            return norm[key]
    return ""


BASE_SUFFIX = re.compile(r"_\d+$")


def base_name(gene):
    """ResFinder and PlasmidFinder append an allele number (blaZ_29, tet(J)_1)
    that AMRFinderPlus does not, so strip a trailing _<number> before gene names
    from different databases are compared or grouped."""
    return BASE_SUFFIX.sub("", gene or "")


def contig_id(name):
    """shovill/Prokka contig name as the analysis tools report it (first token)."""
    return (name or "").split()[0]


def num(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def span(a, b):
    a, b = int(num(a)), int(num(b))
    return (min(a, b), max(a, b))


def overlaps(s1, e1, s2, e2):
    return s1 <= e2 and s2 <= e1


def gap(s1, e1, s2, e2):
    """Distance in bp between two spans; 0 when they overlap."""
    if overlaps(s1, e1, s2, e2):
        return 0
    return s2 - e1 if s2 > e1 else s1 - e2


# ---------------------------------------------------------------------------
# gene hits

def abricate_hits(path, db):
    hits = []
    for r in read_tsv(path):
        seq = contig_id(pick(r, "SEQUENCE"))
        gene = pick(r, "GENE")
        if not seq or not gene:
            continue
        s, e = span(pick(r, "START"), pick(r, "END"))
        hits.append({
            "gene": gene, "source_db": db, "contig": seq, "start": s, "end": e,
            "pct_id": pick(r, "%IDENTITY"), "pct_cov": pick(r, "%COVERAGE"),
            "gene_type": "REPLICON" if db == "plasmidfinder" else
                         ("VIRULENCE" if db.startswith("vfdb") else "AMR"),
            "product": pick(r, "PRODUCT"),
        })
    return hits


def gene_table_hits(path, gene_type="BIOFILM", db="prokka"):
    """A plain gene, contig, start, end table, as step 9c writes for the biofilm
    and adhesin genes it finds by name in the Prokka annotation."""
    hits = []
    for r in read_tsv(path):
        gene = pick(r, "gene")
        seq = contig_id(pick(r, "contig", "seqid", "sequence"))
        if not gene or not seq:
            continue
        st, en = span(pick(r, "start"), pick(r, "end"))
        hits.append({"gene": gene, "source_db": db, "contig": seq, "start": st,
                     "end": en, "pct_id": "", "pct_cov": "",
                     "gene_type": gene_type, "product": pick(r, "locus_tag")})
    return hits


def amrfinder_hits(path):
    hits = []
    for r in read_tsv(path):
        gene = pick(r, "Element symbol", "Gene symbol")
        if not gene:
            continue
        etype = pick(r, "Element type", "type") or "AMR"
        esub = pick(r, "Element subtype", "subtype")
        seq = contig_id(pick(r, "Contig id", "Contig"))
        s, e = span(pick(r, "Start"), pick(r, "Stop", "End"))
        is_point = esub.upper().startswith("POINT")
        hits.append({
            "gene": gene, "source_db": "amrfinder", "contig": seq,
            "start": s, "end": e,
            "pct_id": pick(r, "% Identity to reference sequence", "% Identity to reference"),
            "pct_cov": pick(r, "% Coverage of reference sequence", "% Coverage of reference"),
            "gene_type": "POINT_MUTATION" if is_point else etype.upper(),
            "product": pick(r, "Sequence name", "Element name"),
        })
    return hits


# ---------------------------------------------------------------------------
# mobile element features

def load_mob(path):
    """contig_id -> plasmid/chromosome context from mob_recon's contig_report."""
    out = {}
    for r in read_tsv(path):
        cid = contig_id(pick(r, "contig_id", "contig", "query_id", "sample_id"))
        if not cid:
            continue
        out[cid] = {
            "molecule_type": pick(r, "molecule_type") or "unknown",
            "cluster": pick(r, "primary_cluster_id"),
            "circularity": pick(r, "circularity_status"),
            "replicons": pick(r, "rep_type(s)", "rep_types"),
            "relaxase": pick(r, "relaxase_type(s)", "relaxase_types"),
            "mpf": pick(r, "mpf_type"),
            "orit": pick(r, "orit_type(s)", "orit_types"),
            "mobility": pick(r, "predicted_mobility"),
            "neighbour": pick(r, "mash_neighbor_identification", "mash_nearest_neighbor"),
        }
    return out


def load_regions_phispy(path):
    """PhiSpy prophage_coordinates.tsv has no header: id, contig, start, stop."""
    regions = []
    if not path or not os.path.exists(path):
        return regions
    with open(path) as fh:
        for ln in fh:
            cells = ln.rstrip("\n").split("\t")
            if len(cells) < 4 or cells[0].lower().startswith(("prophage number", "#")):
                continue
            try:
                s, e = span(cells[2], cells[3])
            except ValueError:
                continue
            regions.append({"contig": contig_id(cells[1]), "start": s, "end": e,
                            "label": "prophage_%s" % cells[0]})
    return regions


def load_integrons(path):
    """IntegronFinder .integrons -> one region per integron, plus its type."""
    by_id = {}
    for r in read_tsv(path, comment="# "):
        iid = pick(r, "ID_integron")
        contig = contig_id(pick(r, "ID_replicon"))
        if not iid or not contig:
            continue
        s, e = span(pick(r, "pos_beg"), pick(r, "pos_end"))
        key = (contig, iid)
        cur = by_id.setdefault(key, {"contig": contig, "start": s, "end": e,
                                     "label": iid, "type": pick(r, "type")})
        cur["start"] = min(cur["start"], s)
        cur["end"] = max(cur["end"], e)
        if not cur["type"]:
            cur["type"] = pick(r, "type")
    # CALIN and In0 elements have no integrase or no cassette; keep the type so
    # the call can say which kind of element the gene sits in.
    return list(by_id.values())


def load_is(path):
    """ISEScan .tsv -> IS copies (complete and partial, the type column says which)."""
    out = []
    for r in read_tsv(path):
        contig = contig_id(pick(r, "seqID"))
        if not contig:
            continue
        s, e = span(pick(r, "isBegin"), pick(r, "isEnd"))
        out.append({"contig": contig, "start": s, "end": e,
                    "family": pick(r, "family") or "IS",
                    "complete": pick(r, "type") == "c"})
    return out


def load_conjscan(path):
    """macsyfinder/CONJscan best_solution.tsv -> conjugative systems per contig."""
    systems = {}
    for r in read_tsv(path, comment="#"):
        contig = contig_id(pick(r, "replicon", "hit_id"))
        model = pick(r, "model_fqn", "sys_id", "model")
        if not contig or not model:
            continue
        systems.setdefault(contig, set()).add(model.split("/")[-1])
    return {k: ",".join(sorted(v)) for k, v in systems.items()}


def load_contig_uniqueness(path):
    out = {}
    for r in read_tsv(path):
        cid = contig_id(pick(r, "contig"))
        if cid:
            out[cid] = {"length": num(pick(r, "length_bp")),
                        "pct_in_relatives": num(pick(r, "pct_in_relatives"), -1.0)}
    return out


def load_relatives(path):
    """step 12 relatives_genes.tsv: db, gene, n_with_gene, n_relatives."""
    out = {}
    n_rel = 0
    for r in read_tsv(path):
        gene = pick(r, "gene")
        if not gene:
            continue
        n = int(num(pick(r, "n_relatives_with_gene")))
        tot = int(num(pick(r, "n_relatives")))
        n_rel = max(n_rel, tot)
        for key in {gene, base_name(gene)}:
            prev = out.get(key, (0, tot))
            out[key] = (max(prev[0], n), tot)
    return out, n_rel


def load_sccmec(path):
    """staphopia-sccmec True/False table -> the types called True."""
    rows = read_tsv(path)
    if not rows:
        return ""
    types = [k for k, v in rows[0].items()
             if str(v).lower() == "true" and k.lower() not in ("sample", "meca")]
    return ",".join(types)


# ---------------------------------------------------------------------------
# the call

MEC_GENES = re.compile(r"^mec[AIR]", re.I)


def classify(hit, ctx, args):
    """Return (call, confidence, [evidence strings]) for one gene hit."""
    ev = []
    acquired_strong = False

    if hit["gene_type"] == "POINT_MUTATION":
        return ("core (chromosomal point mutation)", "high",
                ["AMRFinderPlus point mutation, not an acquired gene"])

    mol = ctx["mob"].get("molecule_type", "unknown")
    if mol == "plasmid":
        ev.append("contig called plasmid by mob_recon"
                  + (" (cluster %s" % ctx["mob"]["cluster"] if ctx["mob"].get("cluster") else "")
                  + (", %s" % ctx["mob"]["replicons"] if ctx["mob"].get("replicons") else "")
                  + (")" if ctx["mob"].get("cluster") else ""))
        acquired_strong = True
    if ctx["prophage"]:
        ev.append("inside %s (PhiSpy)" % ctx["prophage"])
        acquired_strong = True
    if ctx["integron"]:
        ev.append("inside integron %s (%s)" % (ctx["integron"], ctx["integron_type"] or "type n/a"))
        acquired_strong = True
    if MEC_GENES.match(hit["gene"]) and ctx["sccmec"]:
        ev.append("SCCmec %s (staphopia-sccmec)" % ctx["sccmec"])
        acquired_strong = True
    if ctx["is_distance"] is not None and ctx["is_distance"] <= args.flank_kb * 1000:
        ev.append("%s element %s bp away%s"
                  % (ctx["is_family"], ctx["is_distance"],
                     "" if ctx["is_complete"] else " (partial)"))
        if ctx["is_distance"] == 0 or ctx["is_complete"]:
            acquired_strong = True
    if mol != "plasmid" and (ctx["mob"].get("relaxase") or ctx["conjscan"]):
        ev.append("conjugation machinery on the same chromosomal contig (%s)"
                  % (ctx["conjscan"] or ctx["mob"].get("relaxase")))

    pct_rel = ctx["pct_in_relatives"]
    n_with, n_rel = ctx["in_relatives"]
    rel_known = n_rel > 0
    if rel_known and n_with == 0:
        ev.append("absent from all %d closest public strains" % n_rel)
    elif rel_known and n_with < n_rel:
        ev.append("in %d of %d closest public strains" % (n_with, n_rel))
    elif rel_known:
        ev.append("in all %d closest public strains" % n_rel)
    if pct_rel is not None and pct_rel >= 0:
        ev.append("%.0f%% of the contig aligns to the relatives" % pct_rel)

    accessory_contig = pct_rel is not None and 0 <= pct_rel < args.unique_pct
    if accessory_contig:
        ev.append("contig is strain-specific (step 13)")

    short_contig = ctx["contig_length"] and ctx["contig_length"] < args.short_contig_bp
    near_edge = (ctx["dist_to_end"] is not None
                 and ctx["dist_to_end"] < args.flank_kb * 1000)
    if short_contig:
        ev.append("contig only %d bp, so the context may be cut off"
                  % int(ctx["contig_length"]))
    elif near_edge:
        ev.append("%d bp to the contig end, so the context may be cut off"
                  % int(ctx["dist_to_end"]))

    if acquired_strong:
        return ("acquired", "high", ev)
    if accessory_contig or (rel_known and n_with == 0):
        return ("acquired", "moderate", ev)
    if mol == "chromosome" and rel_known and n_with == n_rel and not short_contig:
        return ("core", "high", ev)
    if rel_known and n_with == n_rel:
        return ("core", "moderate", ev)
    # Genes found by name in the Prokka annotation (step 9c) are in no ABRicate
    # database, so the per-gene relatives check of step 12b cannot cover them.
    # For those the DNA around the gene decides: a gene on a long chromosomal
    # contig that aligns almost end to end to the closest relatives sits in DNA
    # the species shares, which is what core means.
    if (mol != "plasmid" and not short_contig and pct_rel is not None
            and pct_rel >= args.core_pct):
        return ("core", "moderate", ev)
    return ("undetermined", "low", ev)


def element_of(hit, ctx, args):
    """Short name of the element the gene sits on, for the summary table."""
    if hit["gene_type"] == "POINT_MUTATION":
        return "chromosome (point mutation)"
    if ctx["prophage"]:
        return "prophage"
    if ctx["integron"]:
        return "integron (%s)" % (ctx["integron_type"] or "type n/a")
    if MEC_GENES.match(hit["gene"]) and ctx["sccmec"]:
        return "SCCmec"
    if ctx["mob"].get("molecule_type") == "plasmid":
        rep = ctx["mob"].get("replicons") or ctx["mob"].get("cluster") or "unnamed"
        return "plasmid (%s)" % rep
    if ctx["is_distance"] == 0:
        return "within %s" % ctx["is_family"]
    if ctx["is_distance"] is not None and ctx["is_distance"] <= args.flank_kb * 1000:
        return "chromosome, %s %d bp away" % (ctx["is_family"], ctx["is_distance"])
    if ctx["mob"].get("molecule_type") == "chromosome":
        return "chromosome"
    return "unplaced contig"


# ---------------------------------------------------------------------------

HIT_COLUMNS = [
    "sample", "species", "gene", "gene_base", "gene_type", "source_db", "pct_identity",
    "pct_coverage", "contig", "start", "end", "contig_bp", "dist_to_contig_end",
    "molecule_type", "plasmid_cluster", "circularity", "contig_replicons",
    "relaxase", "mpf_type", "orit", "predicted_mobility", "mash_neighbour",
    "prophage", "integron", "integron_type", "nearest_IS", "IS_distance_bp",
    "conjugative_system", "sccmec", "pct_contig_in_relatives",
    "relatives_with_gene", "n_relatives", "replicon_plausibility",
    "element", "call", "confidence", "evidence",
]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--species", default="")
    p.add_argument("--abricate", action="append", default=[],
                   metavar="DB=FILE", help="ABRicate table, e.g. resfinder=08_safety/S/resfinder.tab")
    p.add_argument("--amrfinder")
    p.add_argument("--gene-table", action="append", default=[],
                   metavar="TYPE=FILE",
                   help="gene/contig/start/end table, e.g. BIOFILM=16_biofilm/S.loci.tsv")
    p.add_argument("--mob-contig-report")
    p.add_argument("--phispy")
    p.add_argument("--isescan")
    p.add_argument("--integrons")
    p.add_argument("--conjscan")
    p.add_argument("--contig-uniqueness")
    p.add_argument("--relatives-genes")
    p.add_argument("--sccmec")
    p.add_argument("--flank-kb", type=float, default=10.0,
                   help="an IS this far from a gene counts as flanking (default 10)")
    p.add_argument("--unique-pct", type=float, default=50.0,
                   help="contig is strain-specific below this %% in relatives (default 50)")
    p.add_argument("--core-pct", type=float, default=90.0,
                   help="a gene on a chromosomal contig at least this %% present "
                        "in the relatives counts as core when no per-gene "
                        "relatives data exists (default 90)")
    p.add_argument("--short-contig-bp", type=float, default=20000.0,
                   help="below this the contig is too short to judge context (default 20000)")
    p.add_argument("--out-hits", required=True)
    p.add_argument("--out-calls", required=True)
    args = p.parse_args()

    hits = []
    for spec in args.abricate:
        if "=" not in spec:
            sys.exit("--abricate needs DB=FILE, got %r" % spec)
        db, path = spec.split("=", 1)
        hits += abricate_hits(path, db)
    if args.amrfinder:
        hits += amrfinder_hits(args.amrfinder)
    for spec in args.gene_table:
        if "=" not in spec:
            sys.exit("--gene-table needs TYPE=FILE, got %r" % spec)
        gtype, path = spec.split("=", 1)
        hits += gene_table_hits(path, gene_type=gtype.upper())

    mob = load_mob(args.mob_contig_report)
    prophages = load_regions_phispy(args.phispy)
    integrons = load_integrons(args.integrons)
    iselems = load_is(args.isescan)
    conj = load_conjscan(args.conjscan)
    uniq = load_contig_uniqueness(args.contig_uniqueness)
    relatives, n_relatives = load_relatives(args.relatives_genes)
    sccmec = load_sccmec(args.sccmec)

    rows = []
    for h in hits:
        c = h["contig"]
        ctx = {
            "mob": mob.get(c, {}),
            "conjscan": conj.get(c, ""),
            "sccmec": sccmec,
            "contig_length": uniq.get(c, {}).get("length", 0.0),
            "pct_in_relatives": uniq.get(c, {}).get("pct_in_relatives", None),
            "in_relatives": (relatives.get(h["gene"])
                             or relatives.get(base_name(h["gene"]), (0, 0))) if relatives else (0, 0),
            "prophage": "", "integron": "", "integron_type": "",
            "is_distance": None, "is_family": "", "is_complete": False,
            "dist_to_end": None,
        }
        if ctx["contig_length"]:
            ctx["dist_to_end"] = min(h["start"], ctx["contig_length"] - h["end"])
        for r in prophages:
            if r["contig"] == c and overlaps(h["start"], h["end"], r["start"], r["end"]):
                ctx["prophage"] = r["label"]
                break
        for r in integrons:
            if r["contig"] == c and overlaps(h["start"], h["end"], r["start"], r["end"]):
                ctx["integron"] = r["label"]
                ctx["integron_type"] = r.get("type", "")
                break
        for r in iselems:
            if r["contig"] != c:
                continue
            d = abs(gap(h["start"], h["end"], r["start"], r["end"]))
            if ctx["is_distance"] is None or d < ctx["is_distance"]:
                ctx["is_distance"], ctx["is_family"] = d, r["family"]
                ctx["is_complete"] = r["complete"]

        call, conf, ev = classify(h, ctx, args)
        plaus = (rep_plausible(h["gene"], args.species)
                 if h["gene_type"] == "REPLICON" else "")
        if plaus == "implausible_for_taxon":
            ev.append("replicon family is not expected in %s: check the hit length "
                      "and whether mob_recon calls this contig a plasmid" % args.species)
            if ctx["mob"].get("molecule_type") != "plasmid":
                call, conf = "likely_false_positive", "moderate"
        rows.append({
            "sample": args.sample, "species": args.species, "gene": h["gene"],
            "gene_base": base_name(h["gene"]),
            "gene_type": h["gene_type"], "source_db": h["source_db"],
            "pct_identity": h["pct_id"], "pct_coverage": h["pct_cov"],
            "contig": c, "start": h["start"], "end": h["end"],
            "contig_bp": int(ctx["contig_length"]) if ctx["contig_length"] else "NA",
            "dist_to_contig_end": int(ctx["dist_to_end"]) if ctx["dist_to_end"] is not None else "NA",
            "molecule_type": ctx["mob"].get("molecule_type", "NA"),
            "plasmid_cluster": ctx["mob"].get("cluster", ""),
            "circularity": ctx["mob"].get("circularity", ""),
            "contig_replicons": ctx["mob"].get("replicons", ""),
            "relaxase": ctx["mob"].get("relaxase", ""),
            "mpf_type": ctx["mob"].get("mpf", ""),
            "orit": ctx["mob"].get("orit", ""),
            "predicted_mobility": ctx["mob"].get("mobility", ""),
            "mash_neighbour": ctx["mob"].get("neighbour", ""),
            "prophage": ctx["prophage"], "integron": ctx["integron"],
            "integron_type": ctx["integron_type"],
            "nearest_IS": ctx["is_family"],
            "IS_distance_bp": ctx["is_distance"] if ctx["is_distance"] is not None else "NA",
            "conjugative_system": ctx["conjscan"], "sccmec": ctx["sccmec"],
            "pct_contig_in_relatives": ("%.1f" % ctx["pct_in_relatives"]
                                        if ctx["pct_in_relatives"] is not None
                                        and ctx["pct_in_relatives"] >= 0 else "NA"),
            "relatives_with_gene": ctx["in_relatives"][0] if relatives else "NA",
            "n_relatives": n_relatives or "NA",
            "replicon_plausibility": plaus,
            "element": element_of(h, ctx, args), "call": call, "confidence": conf,
            "evidence": "; ".join(ev),
        })

    os.makedirs(os.path.dirname(os.path.abspath(args.out_hits)), exist_ok=True)
    with open(args.out_hits, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HIT_COLUMNS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["gene_type"], r["gene"], r["contig"])):
            w.writerow(r)

    # one row per gene: the strongest call over that gene's copies
    rank = {"high": 3, "moderate": 2, "low": 1}
    order = {"acquired": 4, "likely_false_positive": 3, "core": 2,
             "core (chromosomal point mutation)": 2, "undetermined": 1}
    best = {}
    for r in rows:
        key = (r["gene_base"], r["gene_type"])
        cur = best.get(key)
        score = (order.get(r["call"], 0), rank.get(r["confidence"], 0))
        if cur is None or score > cur[0]:
            best[key] = [score, r, {r["element"]}, {r["contig"]}, {r["gene"]}]
            if cur is not None:
                best[key][2] |= cur[2]; best[key][3] |= cur[3]; best[key][4] |= cur[4]
        else:
            cur[2].add(r["element"])
            cur[3].add(r["contig"])
            cur[4].add(r["gene"])
    with open(args.out_calls, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "species", "gene", "gene_type", "database_names",
                    "copies", "call", "confidence", "element", "contigs",
                    "evidence"])
        for (gene, gtype), (_s, r, elements, contigs, names) in sorted(
                best.items(), key=lambda kv: (kv[0][1], kv[0][0])):
            w.writerow([args.sample, args.species, gene, gtype,
                        ",".join(sorted(names)), len(contigs),
                        r["call"], r["confidence"], ",".join(sorted(elements)),
                        ",".join(sorted(contigs)), r["evidence"]])

    print("%s: %d gene hits placed (%d genes), %s"
          % (args.sample, len(rows), len(best), args.out_calls))


if __name__ == "__main__":
    main()
