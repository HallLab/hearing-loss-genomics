# ZNF175 carriers × tinnitus (389.4) across PMBB releases, under several masks

**Question.** Among genotyped participants labelled case / control for tinnitus with Park's rule
(`../tinnitus_park_codes`), how many carry a qualifying ZNF175 variant, under Park's mask and under
BRaVa, in each release?

TCOF1 is out of scope for this round (it is a Hui 2023 hearing-loss gene, not a Park tinnitus gene).

## Pipeline

| step | script | what |
|---|---|---|
| 01 | `01_extract_znf175.sh` (LSF) | ZNF175 window 19:51,571,283-51,592,510 (GRCh38) from the GL exome pVCF of Freeze17, v2.0, v3.0, v4.0 → `norm -a -m-any` → ID `19:pos:ref:alt`. v3/v4 records say `chr19` and are renamed. v1 releases are skipped (imputed array only). |
| 02 | `02_annotate.sh` (LSF) | Annotate the **union** (544 variants) once: ANNOVAR refGene + dbNSFP 4.7a (REVEL, AlphaMissense) + gnomAD 4.1. Also gnomAD v2.1.1 exomes (GRCh38 liftover) per ancestry, and the PMBB v4 release VEP (LOFTEE, SpliceAI, CADD) for BRaVa. |
| 03 | `03_masks.py` | One row per variant, each mask a column → `results/znf175_variant_masks.tsv`. BRaVa rules are imported from `analysis/pmbb_hl_brava/phase_2/scripts/01_build_masks.py`, not re-typed. |
| 04 | `04_carriers.py` | Carriers (≥ 1 alt allele at a mask variant) × tinnitus labels → `results/znf175_carriers_by_mask.tsv`. Carrier IDs go to `data/` (gitignored). |

Run 03/04 with `/appl/python-3.12/bin/python3`; the project venv lacks `openpyxl`.

### Masks

- **park_pLOF**: ANNOVAR RefSeq frameshift / stopgain / stoploss / splicing, rare (≤ 0.1%) in **both**
  gnomAD v2 AFR and NFE. Per-ancestry, as Park did: E40fs is 0.25% overall but rare in AFR and NFE,
  and it is in Park's list.
- **park_missense**: nonsynonymous SNV with REVEL ≥ 0.5, same frequency rule.
- **brava_***: one transcript (MANE > canonical), any continental gnomAD v4 AF ≤ 1%.
  - pLOF = LOFTEE HC.
  - pDM = REVEL ≥ 0.773 or CADD ≥ 28.1, or SpliceAI ≥ 0.2, or LOFTEE LC.
  - `brava_am_*` adds AlphaMissense (likely) pathogenic to pDM.

## Positive control — Park's own variants

Freeze17 has **exactly 9 park_pLOF variants, the same 9 as Park Table S23** (matched by HGVS
`NM_007147:c.`, since S23 is hg19). The mask reproduces Park's variant set.

Park's S23 implies 35 alleles over 10,900 people. Among the 9,249 we can link to a phenotype we see
27 alleles over 8 of the 9 variants. The ninth variant's carrier is among the unlinked.

## How BRaVa reads Park's 9 pLOFs

| variant | Park AC | LOFTEE | BRaVa |
|---|--:|---|---|
| E40fs (exon 3) | 14 | HC | **excluded: 2.6% in gnomAD v4 EAS** |
| E58X (exon 3) | 1 | HC | pLOF |
| Q466fs, R495X, G527fs, S628fs, Q662X, S684X, K700fs (exon 5/5) | 3, 5, 1, 1, 1, 1, 8 | **LC (END_TRUNC)** | pDM |

7 of Park's 9 pLOFs truncate in the **last exon** (LOFTEE `END_TRUNC`). They likely escape NMD, so
they may not abolish the protein. The most frequent one (E40fs) is common in East Asians.

## Result (2026-11-13) — carriers among tinnitus cases vs controls

| mask | cohort | carrier cases | carrier controls | OR | Fisher p |
|---|---|--:|--:|--:|--:|
| **park_pLOF** | **F17 11K WES (Park)** | **4 / 131 (3.05%)** | **20 / 8,346 (0.24%)** | **13.1** | **4.6e-4** |
| | v2.0 | 5 / 841 (0.59%) | 149 / 38,723 (0.38%) | 1.55 | 0.27 |
| | v2.3 | 6 / 1,243 (0.48%) | 144 / 37,325 (0.39%) | 1.25 | 0.49 |
| | v3.0 | 9 / 1,820 (0.49%) | 191 / 47,986 (0.40%) | 1.24 | 0.45 |
| | v4.0 | 12 / 2,580 (0.47%) | 258 / 58,316 (0.44%) | 1.05 | 0.76 |
| **brava_pLOF** | all cohorts | **0** | 1 / 3 / 3 / 6 / 7 | — | 1 |
| **brava_pLOF_pDM** | F17 | 4 / 131 (3.05%) | 12 / 8,346 (0.14%) | 21.9 | 8.6e-5 |
| | v4.0 | 7 / 2,580 (0.27%) | 120 / 58,316 (0.21%) | 1.32 | 0.50 |
| **brava_am_pLOF_pDM** | F17 | 4 / 131 (3.05%) | 64 / 8,346 (0.77%) | 4.08 | 0.021 |
| | v4.0 | 18 / 2,580 (0.70%) | 497 / 58,316 (0.85%) | 0.82 | 0.51 |

The full table is in `results/znf175_carriers_by_mask.tsv`.

## Reading

1. **The signal is a Freeze17 phenomenon.** In Park's cohort, 3% of tinnitus cases carry a
   park_pLOF against 0.24% of controls (OR 13). From v2 on, the case carrier rate falls to
   ~0.5% and converges on the control rate (~0.4%). By v4 the OR is 1.05. The 4 F17 carrier-cases
   do not grow: v4 has 12 carrier-cases out of 2,580, the background rate.
2. **No ZNF175 carrier case is a high-confidence LoF.** Under BRaVa pLOF (LOFTEE HC) there are
   **0 carrier cases in every release**. Every F17 carrier-case carries a last-exon truncation (BRaVa
   pDM). So the original signal rests on variants LOFTEE would not call loss-of-function.
3. **Count 4, not 8.** Park's analysis reportedly had 8 carrier-cases (see `analysis/chapter_2_v2`). We
   see 4 among linkable participants, the same 4 as Chapter 2. The 4-vs-8 gap is still open
   (`analysis/chapter_2_v2/strategy_8_vs_4_carriers.md`). Unlinked Freeze17 participants and a
   different EHR pull are candidates; nothing here resolves it.
4. **Not independent cohorts.** v2–v4 contain the Freeze17 people under different IDs (no on-disk
   bridge). The later columns are an enlarged cohort that includes F17, not a replication on new
   people, and that makes the dilution more telling.

These are carrier counts with an unadjusted Fisher test, for orientation only. They are not a
burden test (no ancestry stratification, PCs, age or sex).
