# Positive control — the BRaVa burden pipeline recovers BRCA2 in breast cancer

**Hall Lab × Epstein Lab · PMBB-Release-2026-4.0 · November 2026**
Andre Rico · companion to `hl_pmbb_v4_results_w_brava`

> **Why this page exists.** The hearing-loss burden analysis found nothing significant
> under any annotation. A null from a pipeline that has never found anything cannot be
> read: it fits "there is nothing to find" and "this pipeline cannot find things"
> equally well. The synonymous control already ruled out false positives. This page
> rules out the other failure, a pipeline that **cannot** find a real signal.

---

> ### How to use this page
>
> **Lines marked `SAY` are the talk**, about five minutes read in order. Sections marked
> `BACKUP` answer specific questions and are not presented. Every number is read from
> the file that produced it; source paths are at the bottom.

---

## 1 · The answer

> **SAY —** *"We ran the exact pipeline from the hearing-loss analysis on a phenotype
> where the answer is already known, female breast cancer, and it found the answer. BRCA2
> is the top gene in the exome, BRCA1 is second, and the third is CHEK2, another known
> breast cancer gene we never pointed it at."*

| | result |
|---|---|
| **Declared test** | BRCA2, pure BRaVa, combined cohort, below Bonferroni — **passed** |
| BRCA2 | **rank 1 of 16,709**, best cell p = **8.4e-47** (bar 2.99e-06) |
| BRCA1 | rank 2, p = 3.6e-25 |
| CHEK2 | rank 3, p = 1.3e-06, the only other gene past the bar |
| PALB2 | rank 4, p = 3.7e-05, next in line and just below the bar |
| Synonymous control | **flat**: no gene past either bar, and BRCA1/2 synonymous at p 0.40–0.44 |

> **SAY —** *"So the hearing-loss nulls are not a broken pipeline. What this does not
> tell us is whether there was enough power for hearing loss. That is a separate
> question, and I come back to it at the end."*

---

## 2 · The reference result

> **SAY —** *"The reference is Park et al. 2021 in Nature Medicine. It is PMBB, it is
> pLOF gene burden against phecodes, and it is the same paper that reported ZNF175 and
> tinnitus."*

| gene | phenotype | Park 2021 discovery p | Park's reading |
|---|---|---:|---|
| **BRCA2** | Breast cancer | 1.72e-07 | positive control, replicated in 4 biobanks (Table 2) |
| BRCA1 | Breast cancer | 1.29e-04 | "did not meet our significance threshold, due to power" |

Park had about 11,000 exomes in total. We have 3,465 cases and 30,467 controls,
roughly three times the sample, so **BRCA1 is the sharper test**: if the pipeline works
and the sample is larger, the gene Park lacked power for should now appear.

---

## 3 · What we ran, and what was held fixed

> **SAY —** *"The point is to validate this pipeline, not a copy of it. So everything
> except the phenotype is read from where the hearing-loss analysis read it."*

| | |
|---|---|
| **masks** | **the same files**, read in place: pure BRaVa, BRaVa + AlphaMissense, synonymous |
| genotypes, GRM, PCs (11 / 15 / 16), SAIGE 1.5.0 | identical |
| step 2 flags | identical, checked with `diff` against the hearing-loss job script |
| merge: dedup → Cauchy/ACAT → Bonferroni + FDR | identical; `acat` imported from the same file |
| **cohort and null model** | **new**, the one thing a positive control has to change |
| step 1 covariates | AGE, AGE², Batch, PCs; **SEX dropped** because the cohort is women only |

### The phenotype

| | rule |
|---|---|
| sample | women with exome data |
| **cases** | phecode 1.2 `174.1` / `174.11` (female breast cancer) on **≥ 2 distinct dates**: Park's phecode system, our two-date rule |
| **controls** | no `174.x` on any date **and** not in the release's breast tumour registry |
| excluded | one-date cases (481), other `174.x` or registry only (63), and **CREP participants** (§5) |

| cohort | tested | cases | controls |
|---|---:|---:|---:|
| combined | 33,932 | 3,465 | 30,467 |
| EUR | 22,204 | 2,531 | 19,673 |
| AFR | 9,403 | 792 | 8,611 |

---

## 4 · Results

### The declared test, and why it is not just a small p

> **SAY —** *"BRCA2 passes by forty orders of magnitude. But what convinces me is where
> the signal comes from: all of it is in the loss-of-function variants, none in the
> missense set, and none in the synonymous set."*

BRCA2, combined cohort, MAF ≤ 0.01:

| cell | p | β | case alleles | control alleles |
|---|---:|---:|---:|---:|
| **pLOF** | **8.4e-47** | **2.47** | 112 | 119 |
| pDM | 0.65 | −0.05 | 18 | 179 |
| synonymous | 0.25 | 0.11 | 219 | 1,752 |

The 112 alleles are in 3,465 cases and the 119 in 30,467 controls: about 3.2% against
0.4%, a crude odds ratio near 8. The model's β is on the log-odds scale, so β = 2.47 is
an adjusted OR of about 12 (exp 2.47) after age, batch, PCs and relatedness. Either way
it is a large risk-increasing effect, the textbook BRCA2 result.

β gives the **direction**: positive means carriers are more often cases. Read it only
where p is small. The pDM β of −0.05 at p = 0.65 is noise, not protection.

### Across cohorts and annotations

| | BRCA2 | BRCA1 | CHEK2 |
|---|---|---|---|
| combined, BRaVa | **#1**, 8.4e-47 | **#2**, 3.6e-25 | **#3**, 1.3e-06 ✓ |
| EUR, BRaVa | #1, 1.0e-33 | #2, 1.9e-16 | #3, 2.4e-06 ✓ |
| AFR, BRaVa (792 cases) | #1, 1.2e-13 | #2, 1.1e-07 | not signal (#10,739) |
| combined, BRaVa + AM | #1 | #2 | #3 ✓ |

✓ = past Bonferroni. BRCA p-values are the best cell; CHEK2 p-values are the omnibus.
**BRCA1 and BRCA2 are past the bar in every cell of this table.**

> **SAY —** *"CHEK2 is absent in the African-ancestry cohort, which is what you would
> expect: its main risk allele is a European founder variant. A pipeline producing
> artefacts would not get the ancestry pattern right."*

### Calibration

| | burden λ | synonymous λ | synonymous genes past either bar |
|---|---:|---:|---:|
| combined | 0.80 | 0.87 | 0 |
| EUR | 0.85 | 0.92 | 0 |
| AFR | 0.70 | 0.97 | 0 |

λ below 1 means the test is **conservative**, not inflated. The opposite failure,
inflation, would show up as false hits in the synonymous column, and there are none.

### BACKUP · *"What else came up at FDR?"*

`bc` EUR at q < 0.1 adds `CYP2J2` and `SLC13A5` (q 0.06–0.07), and neither has a breast
cancer prior. That is about the number of false discoveries a 10% FDR is expected to
admit once three true genes are in the list. Neither appears in the combined cohort.

### BACKUP · *"The omnibus p prints as zero?"*

The Cauchy combination inherited from `pmbb_hl` underflows once a cell is below
~1e-17. It changes no decision, since the bar is 3e-06, but for genes this strong the
**best-cell p is the number to quote**, and this page does.

---

## 5 · The CREP flag — the one thing that could have hidden the answer

> **SAY —** *"One finding from this is worth knowing for every PMBB analysis. The
> covariate table has a flag for people sampled through Penn's Cancer Risk Evaluation
> Program. We expected them to inflate BRCA. They did the opposite: they hide it."*

**What the flag is.** The PMBB team's v3.0 correction notice defines it: samples
collected through Penn Medicine's **Cancer Risk Evaluation Program (CREP)**, for people
with a personal or family history of cancer or a known hereditary syndrome. The team
recommends considering excluding them from cancer analyses. The release's own
documentation page does not mention the column. There are 2,832 flagged people in v4.0.

The family history agrees:

| | not flagged | flagged |
|---|---:|---:|
| people | 68,093 | 2,832 |
| female | 50% | **91%** |
| family history of breast cancer * | 34.7% | **86.4%** |
| family history of ovarian cancer * | 18.5% | **50.9%** |

\* among people with any family history recorded.

**What it does to the result.** We excluded them, as the PMBB team recommends, and ran
a sensitivity arm with them kept in:

| BRCA pLOF, MAF ≤ 0.01 | case alleles | control alleles | β | p |
|---|---:|---:|---:|---:|
| BRCA2, excluded | 112 | 119 | 2.47 | 8.4e-47 |
| BRCA2, **kept** | 263 | **493** | **0.81** | 1.0e-23 |
| BRCA1, excluded | 59 | 62 | 2.41 | 3.6e-25 |
| BRCA1, **kept** | 185 | **468** | **0.38** | 1.7e-04 ✗ |

> **SAY —** *"Most of their BRCA carriers have not had cancer, probably relatives found
> through cascade testing, so they land in the controls. The effect shrinks by three to
> six times and BRCA1 disappears. The bias runs toward the null."*

**Why it matters beyond this page:** an ascertainment group in the controls can hide a
true signal, not only fake one. It is worth asking for every PMBB phenotype, hearing
loss included, whether any recruitment-selected group lands in the controls.

### BACKUP · *"Why not use the flag as a covariate?"*

The flag selects people **because of** the genotype being tested. Adjusting for it asks
the model to discount exactly the carriers the test is about. When selection depends on
the exposure, the group is removed rather than adjusted for, and that is also what the
PMBB team recommends.

### BACKUP · *"Did anything else change when CREP was kept?"*

CHEK2 and PALB2 moved the other way: CREP added mostly **cases** (CHEK2 +18 case
alleles, +20 control; PALB2 +12 / +9), β stayed put, and PALB2 crossed the bar on the
larger sample. A plausible reading, not verified, is that cascade testing has
historically concentrated on BRCA families.

---

## 6 · What this licenses, and what it does not

> **SAY —** *"Three things this does not cover, so nobody over-reads it."*

| | |
|---|---|
| ✅ **the pipeline works** | masks, null model, step 2, dedup, ACAT and bars detect a real rare-variant association at PMBB scale, from the right mask, with clean controls |
| ✅ **the hearing-loss nulls are not a pipeline failure** | the same code, the same masks, the same bars |
| ⚠️ **not power for hearing loss** | BRCA2 is a large effect (OR ≈ 8–12) with 3,465 cases. Hearing-loss genes are expected to be rarer and weaker; power is answered in `pmbb_hl/rare_variant/phase_6` |
| ⚠️ **not the hearing-loss phenotypes** | cohort construction is the one part a positive control has to replace |
| ⚠️ **not the ExWAS arm** | pathogenic BRCA alleles are far below MAF 0.01; the common-variant arm needs its own control |

---

## Sources

| | |
|---|---|
| pre-registration (written before the run) | `analysis/pmbb_hl_brava_posctl/PREMISES.md` |
| findings | `analysis/pmbb_hl_brava_posctl/phase_5/results/FINDINGS.md` |
| cohort | `phase_1/results/01_cohorts.json` |
| covariates | `phase_3/results/01_covariates.json` |
| merged results | `phase_4/results/omnibus_*.tsv`, `cells_*.tsv`, `03_merge.json` |
| declared test and λ | `phase_5/results/01_evaluate.json`, `01_brca.tsv`, `01_brca_cells.tsv` |
| SAIGE jobs | step 1 `50066327`; step 2 `50066328` (264 tasks; 85 and 141 rerun as `50066742` after node aborts) |
| reference | Park et al. 2021, *Nat Med* — `docs/papers/nihms-1768013.pdf`, Table 2 and p. 4 |
| CREP definition | PMBB v3.0 correction notice, relayed in Slack `pennmed-biobank`, 2025-08-20 |
