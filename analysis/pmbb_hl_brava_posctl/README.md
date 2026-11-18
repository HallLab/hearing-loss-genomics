# `pmbb_hl_brava_posctl` — can the BRaVa burden pipeline find a known answer?

**Hall Lab · PMBB-Release-2026-4.0 · opened 2026-11-02**

`pmbb_hl_brava` found nothing significant for hearing loss. Its synonymous control rules
out false positives; nothing ruled out **false negatives**. This arm runs the same
pipeline on **female breast cancer**, where Park et al. 2021 (*Nat Med*, PMBB) report
BRCA2 pLOF burden at p = 1.72e-07, and checks that it is recovered.

Read [`PREMISES.md`](PREMISES.md) first. It was written before anything ran and fixes
the declared test: **BRCA2, pure BRaVa, `bc` combined, below the Bonferroni bar.**

## Status

| phase | state |
|---|---|
| 1 — cohorts | **done** — `bc` 3,465 cases / 30,471 controls; `bc_crep` 4,453 / 31,927 |
| 3 — covariates | **done** — 33,932 / 22,204 / 9,403 tested (combined / EUR / AFR), `bc_crep` 36,376 |
| 4 — SAIGE step 1 | **done**, job `50066327` (4 null models) |
| 4 — SAIGE step 2 | **done**, 264/264 — job `50066328`; tasks 85 and 141 aborted on the node at 0 s and were rerun as `50066742` |
| 5 — evaluation | **done** — [`phase_5/results/FINDINGS.md`](phase_5/results/FINDINGS.md) |

## The answer

**Validated.** BRCA2 is rank 1 of 16,709 genes (best cell p = 8.4e-47, bar 2.99e-06),
driven by pLOF and not by pDM or synonymous. BRCA1 is rank 2, the only other
Bonferroni hit is **CHEK2** (rank 3), and **PALB2** is rank 4, just below the bar. Synonymous control flat in every arm.

**The CREP flag cut the other way from what was pre-registered:** including those women
*weakens* BRCA, because most of their BRCA carriers are unaffected and enter as
controls. Excluding them was right, but because of control contamination, not case
inflation.

## What is inherited, and what is not

| | |
|---|---|
| masks | **read in place** from `pmbb_hl_brava/phase_4/data/` — the exact split files the hearing-loss step 2 read |
| genotypes, GRM, PC counts, SAIGE container | identical |
| step 2 flags | identical — checked by `diff` against `pmbb_hl_brava/phase_4/scripts/07_saige_step2_other_phenos.bsub` |
| step 1 flags | identical except SEX removed (women only — constant column) |
| merge | `acat` imported from `pmbb_hl`; same dedup key and bars |
| **cohort and null model** | **new** — the one thing a positive control must change |

## Layout

```
PREMISES.md                          written before anything ran
phase_1/scripts/00_extract_release_tables.sh   174.x rows from phecode 1.2
        scripts/01_cohorts.py        bc (CREP excluded) and bc_crep, asserts they differ only by the flag
phase_3/scripts/01_build_covariates.py         release PCs 11/15/16, no SEX
phase_4/scripts/01_saige_step1.bsub  4 null models
        scripts/02_saige_step2.bsub  264 tasks: burden · burden_am · synonymous
        scripts/03_merge_results.py  dedup → ACAT → bars
phase_5/scripts/01_evaluate.py       the declared test; verdict from the primary line only
```
