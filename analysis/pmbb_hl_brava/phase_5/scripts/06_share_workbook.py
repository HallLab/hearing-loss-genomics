#!/usr/bin/env python3
"""
Phase 5 (BRaVa) -- one workbook to send to collaborators: the full gene table for broad
hearing loss (combined ancestry) under both annotations, the ClinGen result, and the
breast-cancer positive control.

NOTHING IS RE-RUN. Every number is read from files already on disk:
  ours   pmbb_hl/rare_variant/phase_4/results/{omnibus,cells}_broad_combined.tsv
  BRaVa  pmbb_hl_brava/phase_4/results/{omnibus,cells}_burden_broad_combined.tsv
         (pure BRaVa -- the arm the declared ClinGen test was run on, not burden_am)
  posctl pmbb_hl_brava_posctl/phase_4|5/results/

The enrichment is recomputed here with the same hypergeometric as 01_enrichment.py and
checked against the JSON both arms wrote; a mismatch stops the script.

Run with a Python that has pandas + openpyxl (e.g. the biofilter-jupyter conda env).
"""
import json
import sys
from pathlib import Path

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from math import comb

HERE = Path(__file__).resolve().parents[1]
ANALYSIS = HERE.parents[1]
OURS4 = ANALYSIS / "pmbb_hl/rare_variant/phase_4/results"
OURS5 = ANALYSIS / "pmbb_hl/rare_variant/phase_5"
BRAVA4 = ANALYSIS / "pmbb_hl_brava/phase_4/results"
BRAVA5 = ANALYSIS / "pmbb_hl_brava/phase_5/results"
POS4 = ANALYSIS / "pmbb_hl_brava_posctl/phase_4/results"
POS5 = ANALYSIS / "pmbb_hl_brava_posctl/phase_5/results"
CLINGEN = OURS5 / "data/clingen_hl_genes.tsv"
OUT = HERE / "results/PMBB_hearing_loss_gene_burden.xlsx"

DEPTH = 50
DS = ["Definitive", "Strong"]
COHORT = {"cases": 6752, "controls": 50755}          # pmbb_hl phase_1 01_cohorts.json
POSCTL = {"cases": 3465, "controls": 30467}          # posctl FINDINGS.md

HEAD_FILL = PatternFill("solid", fgColor="1F3864")
HEAD_FONT = Font(bold=True, color="FFFFFF")
OURS_FILL = PatternFill("solid", fgColor="DDEBF7")
BRAVA_FILL = PatternFill("solid", fgColor="FCE4D6")
CG_FILL = PatternFill("solid", fgColor="E2EFDA")
BOLD = Font(bold=True)
TITLE = Font(bold=True, size=14)
SCI = "0.00E+00"


def ranked(path):
    d = pd.read_csv(path, sep="\t").sort_values("omnibus_p").reset_index(drop=True)
    d["rank"] = d.index + 1
    return d


def best_cells(path):
    """The cell (mask x MAF cutoff) with the smallest p, per gene."""
    c = pd.read_csv(path, sep="\t")
    c = c.loc[c.groupby("Region").Pvalue.idxmin()]
    return c[["Region", "Group", "max_MAF", "Pvalue", "BETA_Burden",
              "MAC_case", "MAC_control"]].set_index("Region")


def arm(prefix, omnibus, cells):
    o = ranked(omnibus).set_index("Region")
    b = best_cells(cells)
    t = o[["CHR", "rank", "omnibus_p", "fdr_q"]].join(b, how="left")
    t["Group"] = t.Group.str.replace("pLOF_pDM", "pLOF;pDM")
    t = t.rename(columns={
        "rank": "rank", "omnibus_p": "omnibus p", "fdr_q": "FDR q",
        "Group": "driving mask", "max_MAF": "max MAF", "Pvalue": "driving cell p",
        "BETA_Burden": "beta (log OR)", "MAC_case": "case alleles",
        "MAC_control": "control alleles"})
    chr_ = t.pop("CHR")
    t.columns = [f"{prefix} {c}" for c in t.columns]
    return t, chr_


def hypergeom_sf(k, N, K, n):
    """P(X >= k) for X ~ Hypergeometric(N, K, n); exact, same as scipy's sf(k-1)."""
    return sum(comb(K, i) * comb(N - K, n - i)
               for i in range(k, min(K, n) + 1)) / comb(N, n)


def enrich(omnibus_path, genes):
    r = ranked(omnibus_path)
    N, K = len(r), len(genes & set(r.Region))
    top = r.head(DEPTH)
    hits = list(top[top.Region.isin(genes)].Region)
    p = hypergeom_sf(len(hits), N, K, DEPTH) if hits else 1.0
    return {"tested": N, "on_list": K, "observed": len(hits),
            "expected": DEPTH * K / N, "p": p, "genes": hits}


def style_header(ws, row, ncol, fills=None):
    for j in range(1, ncol + 1):
        c = ws.cell(row=row, column=j)
        c.fill = (fills or {}).get(j, HEAD_FILL)
        c.font = HEAD_FONT if (fills or {}).get(j) is None else BOLD
        c.alignment = Alignment(wrap_text=True, vertical="center")


def write_df(ws, df, start_row, sci_cols=(), int_cols=(), fills=None, widths=None):
    for j, col in enumerate(df.columns, 1):
        ws.cell(row=start_row, column=j, value=col)
    style_header(ws, start_row, len(df.columns), fills)
    for i, row in enumerate(df.itertuples(index=False), start_row + 1):
        for j, v in enumerate(row, 1):
            if v is pd.NA or (isinstance(v, float) and pd.isna(v)):
                v = None
            elif hasattr(v, "item"):          # numpy scalar -> python
                v = v.item()
            c = ws.cell(row=i, column=j, value=v)
            name = df.columns[j - 1]
            if name in sci_cols:
                c.number_format = SCI
            elif name in int_cols:
                c.number_format = "#,##0"
    for j, col in enumerate(df.columns, 1):
        w = (widths or {}).get(col, max(10, min(28, len(str(col)) + 2)))
        ws.column_dimensions[get_column_letter(j)].width = w
    return start_row + len(df) + 1


def text_block(ws, lines, row=1, col=1):
    for line in lines:
        if isinstance(line, tuple):
            txt, font = line
        else:
            txt, font = line, None
        c = ws.cell(row=row, column=col, value=txt)
        c.alignment = Alignment(wrap_text=True, vertical="top")
        if font:
            c.font = font
        row += 1
    return row


def main():
    for f in (CLINGEN, OURS4 / "omnibus_broad_combined.tsv",
              BRAVA4 / "omnibus_burden_broad_combined.tsv",
              POS4 / "omnibus_burden_bc_combined.tsv"):
        if not f.exists():
            sys.exit(f"REFUSING: {f} not found")

    cg = pd.read_csv(CLINGEN, sep="\t").set_index("gene").best_classification
    ds_genes = set(cg[cg.isin(DS)].index)

    # ---------------- gene table
    ours, chr_o = arm("Ours", OURS4 / "omnibus_broad_combined.tsv",
                      OURS4 / "cells_broad_combined.tsv")
    brava, chr_b = arm("BRaVa", BRAVA4 / "omnibus_burden_broad_combined.tsv",
                       BRAVA4 / "cells_burden_broad_combined.tsv")
    g = ours.join(brava, how="outer")
    g.insert(0, "chr", chr_o.combine_first(chr_b).astype(int))
    g.insert(1, "ClinGen HL classification", cg.reindex(g.index))
    g.insert(2, "ClinGen Definitive/Strong", g.index.isin(ds_genes))
    g.insert(3, "top 50, ours", g["Ours rank"] <= DEPTH)
    g.insert(4, "top 50, BRaVa", g["BRaVa rank"] <= DEPTH)
    g["rank change (BRaVa - ours)"] = g["BRaVa rank"] - g["Ours rank"]
    g = g.reset_index().rename(columns={"index": "gene", "Region": "gene"})
    g = g.sort_values(["BRaVa rank", "Ours rank"], na_position="last")
    for c in ("Ours rank", "BRaVa rank", "Ours case alleles", "Ours control alleles",
              "BRaVa case alleles", "BRaVa control alleles",
              "rank change (BRaVa - ours)"):
        g[c] = g[c].astype("Int64")

    # ---------------- enrichment, cross-checked
    e_ours = enrich(OURS4 / "omnibus_broad_combined.tsv", ds_genes)
    e_brava = enrich(BRAVA4 / "omnibus_burden_broad_combined.tsv", ds_genes)
    e_syn = enrich(BRAVA4 / "omnibus_synonymous_broad_combined.tsv", ds_genes)
    j_ours = json.loads((OURS5 / "results/02_enrichment.json").read_text())
    j_ours = j_ours["arms"]["broad_combined"]["definitive_strong"]["depths"]["50"]
    j_brava = json.loads((BRAVA5 / "01_enrichment.json").read_text())["declared_test"]
    for mine, theirs, name in ((e_ours, j_ours, "ours"), (e_brava, j_brava, "BRaVa")):
        if mine["observed"] != theirs["observed"] or \
                abs(mine["p"] - theirs["p"]) / theirs["p"] > 1e-6:
            sys.exit(f"REFUSING: enrichment for {name} does not match its JSON "
                     f"({mine['observed']}, {mine['p']:.3e} vs "
                     f"{theirs['observed']}, {theirs['p']:.3e})")

    # ---------------- positive control
    pc = ranked(POS4 / "omnibus_burden_bc_combined.tsv")
    pcb = best_cells(POS4 / "cells_burden_bc_combined.tsv")
    pc = pc.set_index("Region").join(pcb).reset_index().head(10)
    pc_tab = pd.DataFrame({
        "rank": pc["rank"], "gene": pc.Region, "chr": pc.CHR,
        "best cell p": pc.best_cell_p, "omnibus p": pc.omnibus_p.where(pc.omnibus_p > 0),
        "FDR q": pc.fdr_q, "passes Bonferroni": pc.bonferroni_significant,
        "driving mask": pc.Group.str.replace("pLOF_pDM", "pLOF;pDM"),
        "max MAF": pc.max_MAF, "beta (log OR)": pc.BETA_Burden,
        "case alleles": pc.MAC_case.astype(int),
        "control alleles": pc.MAC_control.astype(int)})
    brca_cells = pd.read_csv(POS5 / "01_brca_cells.tsv", sep="\t")
    brca_cells = brca_cells[(brca_cells.arm == "bc_combined")]
    brca_cells = brca_cells[["gene", "set", "Group", "max_MAF", "Pvalue",
                             "BETA_Burden", "MAC_case", "MAC_control"]]
    brca_cells.columns = ["gene", "variant set", "mask", "max MAF", "p",
                          "beta (log OR)", "case alleles", "control alleles"]
    brca_cells["variant set"] = brca_cells["variant set"].replace(
        {"burden": "BRaVa burden", "burden_am": "BRaVa + AlphaMissense"})
    brca_cells = brca_cells[brca_cells["variant set"] != "BRaVa + AlphaMissense"]
    brca_cells["case alleles"] = brca_cells["case alleles"].astype(int)
    brca_cells["control alleles"] = brca_cells["control alleles"].astype(int)
    ev = json.loads((POS5 / "01_evaluate.json").read_text())
    arms_lab = {"burden_bc_combined": "BRaVa, combined",
                "burden_bc_EUR": "BRaVa, EUR",
                "burden_bc_AFR": "BRaVa, AFR",
                "burden_bc_crep_combined": "BRaVa, combined, CREP excluded",
                "synonymous_bc_combined": "synonymous control, combined",
                "synonymous_bc_EUR": "synonymous control, EUR",
                "synonymous_bc_AFR": "synonymous control, AFR"}
    hits = pd.DataFrame([{"analysis": lab, "genes tested": ev["arms"][a]["genes"],
                          "Bonferroni bar": ev["arms"][a]["bar"],
                          "genes past the bar": ", ".join(ev["arms"][a]["bonferroni_hits"])
                          or "none"} for a, lab in arms_lab.items()])

    # ================= workbook
    wb = Workbook()

    # ---- README
    ws = wb.active
    ws.title = "README"
    ws.column_dimensions["A"].width = 120
    text_block(ws, [
        ("PMBB hearing loss: rare-variant gene burden", TITLE),
        "PMBB Release 2026-4.0 (exomes). Hall Lab x Epstein Lab. Prepared 2026-12-07.",
        "",
        ("What was tested", BOLD),
        f"Phenotype: broad hearing loss, all ancestries combined. {COHORT['cases']:,} "
        f"cases and {COHORT['controls']:,} controls. A case needs a hearing-loss "
        "diagnosis on at least 2 separate dates.",
        "Test: SAIGE-GENE+ burden test, one per gene, adjusted for sex, age and "
        "genetic principal components.",
        "Each gene is tested in 9 'cells': 3 variant masks x 3 allele-frequency "
        "cutoffs (MAF <= 0.0001, 0.001, 0.01). The cells are combined into a single "
        "gene-level 'omnibus p' (ACAT), and genes are ranked by that p.",
        "The masks: pLOF (predicted loss of function), pDM (predicted damaging "
        "missense) and pLOF;pDM (both together).",
        "",
        ("Two annotations, side by side", BOLD),
        "Ours: pLOF = frameshift, stop gained/lost, start lost, canonical splice, or "
        "other splice variants with SpliceAI >= 0.2. pDM = AlphaMissense "
        "(likely) pathogenic, or REVEL >= 0.5.",
        "BRaVa: the BRaVa consortium standard, used by All of Us and UK Biobank. "
        "pLOF = LOFTEE high confidence. pDM = missense with REVEL >= 0.773 or "
        "CADD >= 28.1, SpliceAI >= 0.2, or LOFTEE low confidence.",
        "The two share about half of their pLOF variants and a quarter of their pDM "
        "variants. Same people, covariates and null model; only the variant masks "
        "differ.",
        "",
        ("Headline", BOLD),
        "No gene is significant on its own under either annotation: the best omnibus "
        f"p is {g['Ours omnibus p'].min():.1e} (ours) and "
        f"{g['BRaVa omnibus p'].min():.1e} (BRaVa), against a Bonferroni bar of "
        "about 3e-06. No gene has FDR q < 0.10.",
        "What does hold is a class effect: known deafness genes (ClinGen "
        "Definitive/Strong) are over-represented in the top 50, about 18 times more "
        "than chance, under both annotations. The genes that make it into the top 50 "
        "change between annotations: SIX1, GJB3 and COCH are in both; MYO6 and "
        "TMPRSS3 are only in ours; RIPOR2 and CEACAM16 are only in BRaVa. "
        "The ranking result reproduces; the individual genes are not stable.",
        "Positive control: the same BRaVa pipeline run on breast cancer puts BRCA2 "
        "first, BRCA1 second and CHEK2 third, all three past Bonferroni.",
        "",
        ("Sheets", BOLD),
        "Genes: every gene tested, both annotations. Use the column filters to find "
        "a gene or keep only the ClinGen ones. Sorted by BRaVa rank.",
        "ClinGen top 50: the enrichment test and the 7 ClinGen genes that reach "
        "either top 50.",
        "Positive control: breast cancer through the same BRaVa pipeline.",
        "",
        ("Column guide (Genes sheet)", BOLD),
        "rank: position in the exome-wide ranking by omnibus p (1 = strongest).",
        "omnibus p: gene-level p combining all 9 cells. FDR q: Benjamini-Hochberg "
        "q value across all genes.",
        "driving mask / max MAF / driving cell p: the single cell with the smallest p, "
        "i.e. which variants carry the gene's signal.",
        "beta (log OR): effect size for the driving cell. Positive means the variants "
        "are more common in cases (risk), negative means more common in controls.",
        "case alleles / control alleles: number of qualifying rare alleles in cases and "
        f"in controls for that cell. Cases are about "
        f"{COHORT['cases'] / (COHORT['cases'] + COHORT['controls']):.0%} of the "
        "cohort, so a gene with no effect would show roughly 1 case allele for every "
        f"{COHORT['controls'] / COHORT['cases']:.1f} control alleles.",
        "ClinGen HL classification: gene-disease validity from the ClinGen Hearing "
        "Loss expert panel (the list used for the analysis, fixed before it ran). "
        "Blank means the gene is not on the list.",
        "Empty cells under one annotation mean that annotation has no qualifying "
        "variants in the gene.",
    ])

    # ---- Genes
    ws = wb.create_sheet("Genes")
    ocols = [c for c in g.columns if c.startswith("Ours ")]
    bcols = [c for c in g.columns if c.startswith("BRaVa ")]
    fills = {}
    for j, c in enumerate(g.columns, 1):
        if c in ocols:
            fills[j] = OURS_FILL
        elif c in bcols:
            fills[j] = BRAVA_FILL
    sci = {c for c in g.columns if c.endswith((" p", " q"))}
    ints = {c for c in g.columns if "alleles" in c or c.endswith("rank")
            or c.startswith("rank change")}
    end = write_df(ws, g, 1, sci_cols=sci, int_cols=ints, fills=fills,
                   widths={"gene": 12, "chr": 6, "ClinGen HL classification": 14})
    ws.row_dimensions[1].height = 45
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(g.columns))}{end - 1}"
    cg_col = list(g.columns).index("ClinGen Definitive/Strong")
    for r in range(2, end):
        if ws.cell(row=r, column=cg_col + 1).value:
            ws.cell(row=r, column=1).fill = CG_FILL
            ws.cell(row=r, column=1).font = BOLD

    # ---- ClinGen top 50
    ws = wb.create_sheet("ClinGen top 50")
    row = text_block(ws, [
        ("Are known deafness genes over-represented at the top of the ranking?", TITLE),
        f"Test fixed in advance: count ClinGen Definitive/Strong hearing-loss genes in "
        f"the top {DEPTH} of the broad combined ranking; hypergeometric p.",
        "The synonymous control runs the same test on synonymous variants, which should "
        "carry no signal. It finds none.",
        ""])
    enr = pd.DataFrame([
        {"analysis": "Ours", "genes tested": e_ours["tested"],
         "ClinGen genes tested": e_ours["on_list"], "in top 50": e_ours["observed"],
         "expected by chance": round(e_ours["expected"], 2), "p": e_ours["p"],
         "which genes": ", ".join(e_ours["genes"])},
        {"analysis": "BRaVa", "genes tested": e_brava["tested"],
         "ClinGen genes tested": e_brava["on_list"], "in top 50": e_brava["observed"],
         "expected by chance": round(e_brava["expected"], 2), "p": e_brava["p"],
         "which genes": ", ".join(e_brava["genes"])},
        {"analysis": "Synonymous control (BRaVa)", "genes tested": e_syn["tested"],
         "ClinGen genes tested": e_syn["on_list"], "in top 50": e_syn["observed"],
         "expected by chance": round(e_syn["expected"], 2), "p": e_syn["p"],
         "which genes": ", ".join(e_syn["genes"]) or "none"}])
    row = write_df(ws, enr, row, sci_cols={"p"}, int_cols={"genes tested"},
                   widths={"analysis": 28, "which genes": 45}) + 1
    row = text_block(ws, [
        ("The ClinGen genes in either top 50", BOLD),
        "Note the allele counts: tens of case alleles per gene. A few alleles more or "
        "less moves the p by an order of magnitude, which is why the gene list changes "
        "between annotations while the enrichment does not."], row)
    top = g[g["ClinGen Definitive/Strong"] & (g["top 50, ours"] | g["top 50, BRaVa"])]
    top = top.sort_values("Ours rank")
    keep = ["gene", "chr", "ClinGen HL classification", "Ours rank", "Ours omnibus p",
            "Ours driving mask", "Ours max MAF", "Ours case alleles",
            "Ours control alleles", "BRaVa rank", "BRaVa omnibus p",
            "BRaVa driving mask", "BRaVa max MAF", "BRaVa case alleles",
            "BRaVa control alleles"]
    top = top[keep].copy()
    both = (top["Ours rank"] <= DEPTH) & (top["BRaVa rank"] <= DEPTH)
    top["status"] = ["in both" if b else ("ours only" if o <= DEPTH else "BRaVa only")
                     for b, o in zip(both, top["Ours rank"])]
    fills2 = {j: (OURS_FILL if c.startswith("Ours") else BRAVA_FILL)
              for j, c in enumerate(top.columns, 1) if c.startswith(("Ours", "BRaVa"))}
    write_df(ws, top, row, sci_cols={"Ours omnibus p", "BRaVa omnibus p"},
             int_cols={c for c in top.columns if "rank" in c or "alleles" in c},
             fills=fills2, widths={"analysis": 28, "gene": 28})
    ws.column_dimensions["A"].width = 28

    # ---- Positive control
    ws = wb.create_sheet("Positive control")
    row = text_block(ws, [
        ("Positive control: breast cancer through the same BRaVa pipeline", TITLE),
        "Purpose: show that the pipeline finds a real gene when one exists, so the "
        "absence of single-gene hits in hearing loss is not a pipeline failure.",
        f"Women only. {POSCTL['cases']:,} breast cancer cases (phecode 174.1/174.11 on "
        f">= 2 dates) and {POSCTL['controls']:,} controls. Same masks, MAF cutoffs, "
        "omnibus and Bonferroni bar as the hearing-loss analysis.",
        "Expected in advance: BRCA2 (Park et al. 2021, Nat Med, p = 1.72e-07 at ~11k "
        "people).",
        ("Result: VALIDATED. BRCA2 rank 1, BRCA1 rank 2, CHEK2 rank 3, all past "
         "Bonferroni. PALB2 is next (rank 4), just below the bar. The synonymous "
         "control finds nothing.", BOLD),
        "",
        ("Top 10 genes, BRaVa, combined", BOLD),
        "For BRCA1 and BRCA2 the omnibus p is below what the software can represent "
        "(it prints as 0), so it is left blank; the best cell p is the number to "
        "quote."], row)
    row = write_df(ws, pc_tab, row,
                   sci_cols={"best cell p", "omnibus p", "FDR q"},
                   int_cols={"case alleles", "control alleles"},
                   widths={"gene": 12}) + 1
    row = text_block(ws, [
        ("BRCA1 and BRCA2, every cell (combined)", BOLD),
        "The signal sits in pLOF, as biology predicts; damaging missense and "
        "synonymous variants carry nothing."], row)
    row = write_df(ws, brca_cells, row, sci_cols={"p"},
                   int_cols={"case alleles", "control alleles"}) + 1
    row = text_block(ws, [("Genes past Bonferroni, by analysis", BOLD)], row)
    row = write_df(ws, hits, row, sci_cols={"Bonferroni bar"},
                   int_cols={"genes tested"}, widths={"genes past the bar": 30}) + 1
    text_block(ws, [
        ("Note on the CREP flag", BOLD),
        "PMBB recruited some people through the Penn Cancer Risk Evaluation Program "
        "(CREP). For breast cancer they were excluded from the main analysis: "
        "including them adds hundreds of unaffected BRCA1/2 carriers to the controls "
        "and pulls BRCA1 toward the null. With them removed, BRCA2, CHEK2 and PALB2 "
        "pass the bar. Not relevant to hearing loss."], row)
    ws.column_dimensions["A"].width = 30

    OUT.parent.mkdir(parents=True, exist_ok=True)
    wb.save(OUT)

    print(f"genes: {len(g):,} rows  (ours {g['Ours rank'].notna().sum():,}, "
          f"BRaVa {g['BRaVa rank'].notna().sum():,})")
    print(f"enrichment ours : {e_ours['observed']} / {e_ours['expected']:.2f} "
          f"p={e_ours['p']:.2e} {e_ours['genes']}")
    print(f"enrichment BRaVa: {e_brava['observed']} / {e_brava['expected']:.2f} "
          f"p={e_brava['p']:.2e} {e_brava['genes']}")
    print(f"synonymous      : {e_syn['observed']} / {e_syn['expected']:.2f}")
    print(top[["gene", "Ours rank", "BRaVa rank", "status"]].to_string(index=False))
    print(pc_tab[["rank", "gene", "best cell p", "passes Bonferroni"]].head(5)
          .to_string(index=False))
    print(f"written: {OUT}")


if __name__ == "__main__":
    main()
