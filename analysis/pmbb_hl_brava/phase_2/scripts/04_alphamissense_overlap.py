#!/usr/bin/env python3
"""
Phase 2 (BRaVa) -- how much does AlphaMissense add on top of REVEL and CADD?

THE QUESTION, from Nikki Palmiero on 2026-10-28: AlphaMissense captures pDM that REVEL
does not, so should it be kept alongside REVEL and CADD rather than dropped when
following BRaVa? That is a measurable claim and this measures it, rather than arguing
it.

WHAT IS COUNTED. One row per variant, chosen exactly as 04's mask builder chooses it --
protein_coding, MANE Select else canonical, gnomAD broad-ancestry AF <= 0.01 -- and
restricted to the consequences BRaVa's category 2a applies to (missense, start/stop
lost, in-frame indel). LOFTEE HC variants are excluded: they are category 1 and go to
pLOF whatever the missense predictors say, so counting them here would inflate every
cell with variants no pDM rule is deciding.

THE CROSS-TABULATION is over three independent calls on the same variant:

    AM      am_class in {pathogenic, likely_pathogenic}
    REVEL   >= 0.773   (BRaVa's threshold; ours is 0.5 and is reported separately)
    CADD    >= 28.1    (BRaVa's threshold)

The number Nikki's question turns on is **AM and not (REVEL or CADD)** -- variants
AlphaMissense calls damaging that a strict BRaVa pDM would never see.

TWO THRESHOLDS FOR REVEL, reported side by side, because the answer depends on which
pipeline is being discussed. Against BRaVa's 0.773 the unique AlphaMissense contribution
is necessarily larger than against our own 0.5, and quoting one for the other would
overstate or understate the case.

IT COUNTS 41 MORE THAN THE MASK GAINS, and the reason is recorded rather than rounded
away: this script does not drop variants whose SYMBOL is empty, and the mask builder
does (45,534 genome-wide). Those variants have no gene to be assigned to, so they can be
AlphaMissense-only and still never enter a mask. Predicted 320,458,
built 320,417. Quote the built figure.

Run as a 22-task array; the merge is done inline by the caller.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
REL = Path("/static/PMBB/PMBB-Release-2026-4.0/Exome/vep_annotations")
PLINK = Path("/project/hall/analysis/hearing-loss-genomics/analysis/elena"
             "/rarevariant_geneburden/plink_deduplicated")
OUT = HERE / "data/am_overlap"

PROTEIN_ALTERING = {"missense_variant", "start_lost", "stop_lost",
                    "inframe_insertion", "inframe_deletion"}
AM_DM = {"pathogenic", "likely_pathogenic"}
REVEL_BRAVA, REVEL_OURS, CADD_GATE, GNOMAD_MAX_AF = 0.773, 0.5, 28.1, 0.01
GNOMAD_POPS = ["gnomADe_AFR_AF", "gnomADe_AMR_AF", "gnomADe_EAS_AF",
               "gnomADe_NFE_AF", "gnomADe_SAS_AF"]
NEED = ["#Uploaded_variation", "Consequence", "SYMBOL", "BIOTYPE", "LoF",
        "REVEL_score", "CADD_PHRED", "am_class", "am_pathogenicity",
        "SpliceAI_pred", "MANE_SELECT", "CANONICAL"] + GNOMAD_POPS


def num(s):
    if s in (".", "", "-", None):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def max_spliceai(s):
    """Fields 1..4 of SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_*. Reading 2..5 picks up a
    POSITION and clears any threshold -- the mask builder was caught doing exactly
    that, so the range check is kept here too."""
    best = 0.0
    for pred in str(s).split(","):
        q = pred.split("|")
        if len(q) >= 5:
            for x in q[1:5]:
                v = num(x)
                if v is None:
                    continue
                if not 0.0 <= v <= 1.0:
                    raise ValueError(f"SpliceAI score out of range: {v} in {pred!r}")
                best = max(best, v)
    return best


def max_field(s):
    best = None
    for x in str(s).split(","):
        v = num(x)
        if v is not None:
            best = v if best is None else max(best, v)
    return best


def main(chrom):
    bim = PLINK / f"chr{chrom}_deduplicated.bim"
    vep = REL / f"PMBB-Release-2026-4.0_genetic_exome.vep_annotations.chr{chrom}.tsv"
    for f in (bim, vep):
        if not f.exists():
            sys.exit(f"REFUSING: {f} not found")

    bim_ids = set()
    with bim.open() as fh:
        for line in fh:
            p = line.split()[1].split(":")
            if len(p) == 4:
                bim_ids.add(f"chr{p[0]}_{p[1]}_{p[2]}_{p[3]}")

    chosen = {}
    with vep.open() as fh:
        h = fh.readline().rstrip("\n").split("\t")
        missing = [c for c in NEED if c not in h]
        if missing:
            sys.exit(f"REFUSING: chr{chrom} VEP lacks {missing}")
        I = {c: h.index(c) for c in NEED}
        gidx = [I[c] for c in GNOMAD_POPS]

        for line in fh:
            f = line.rstrip("\n").split("\t")
            vid = f[I["#Uploaded_variation"]]
            if vid not in bim_ids or f[I["BIOTYPE"]] != "protein_coding":
                continue
            rank = 2 if f[I["MANE_SELECT"]] not in ("", "-") else (
                1 if f[I["CANONICAL"]] == "YES" else 0)
            if rank == 0:
                continue
            prev = chosen.get(vid)
            if prev is not None and prev["rank"] >= rank:
                continue
            chosen[vid] = {
                "rank": rank, "sym": f[I["SYMBOL"]],
                "cq": set(f[I["Consequence"]].split(",")),
                "lof": f[I["LoF"]],
                "am": f[I["am_class"]],
                "amp": num(f[I["am_pathogenicity"]]),
                "rev": max_field(f[I["REVEL_score"]]),
                "cadd": max_field(f[I["CADD_PHRED"]]),
                "ds": max_spliceai(f[I["SpliceAI_pred"]]),
                "gaf": max((num(f[i]) or 0.0) for i in gidx),
            }

    stats = defaultdict(int)
    genes_am_only = set()
    for vid, r in chosen.items():
        if r["gaf"] > GNOMAD_MAX_AF:
            continue
        if r["lof"] == "HC":           # BRaVa category 1; no pDM rule decides it
            stats["excluded_loftee_hc"] += 1
            continue
        if not (r["cq"] & PROTEIN_ALTERING):
            stats["excluded_not_protein_altering"] += 1
            continue
        stats["eligible"] += 1

        am = r["am"] in AM_DM
        rb = r["rev"] is not None and r["rev"] >= REVEL_BRAVA
        ro = r["rev"] is not None and r["rev"] >= REVEL_OURS
        cd = r["cadd"] is not None and r["cadd"] >= CADD_GATE

        stats["am"] += am
        stats["revel_brava"] += rb
        stats["revel_ours"] += ro
        stats["cadd"] += cd
        stats["revel_missing"] += r["rev"] is None
        stats["am_missing"] += r["am"] in ("", "-", None)

        # ALREADY IN BRaVa'S pDM BY ANOTHER ROUTE. A variant AlphaMissense calls
        # damaging may already be in that mask via SpliceAI (category 2b) or LOFTEE LC
        # (2c). Adding the AM-only count to the mask size without subtracting these
        # would overstate what AlphaMissense actually adds -- they are already there.
        other_route = (r["ds"] >= 0.2) or (r["lof"] == "LC")

        # the cell the question turns on, at both REVEL thresholds
        if am and not (rb or cd):
            stats["am_only_vs_brava"] += 1
            genes_am_only.add(r["sym"])
            if other_route:
                stats["am_only_but_already_in_brava_pdm"] += 1
            else:
                stats["am_only_genuinely_new_to_brava"] += 1
        if am and not (ro or cd):
            stats["am_only_vs_ours_plus_cadd"] += 1
        if am and not ro:
            stats["am_only_vs_our_revel"] += 1
        # and the reverse, so the comparison is not one-sided
        if (rb or cd) and not am:
            stats["revel_or_cadd_only"] += 1
        if am and (rb or cd):
            stats["both"] += 1

    OUT.mkdir(parents=True, exist_ok=True)
    out = {"chrom": chrom, "stats": dict(stats),
           "genes_with_am_only": sorted(genes_am_only)}
    (OUT / f"am_overlap.chr{chrom}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"chr{chrom}: {stats['eligible']:,} eligible, "
          f"{stats['am_only_vs_brava']:,} AM-only against BRaVa's gates")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: 04_alphamissense_overlap.py <chrom 1-22>")
    main(sys.argv[1])
