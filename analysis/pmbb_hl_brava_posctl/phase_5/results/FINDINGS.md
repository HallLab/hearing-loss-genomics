# Findings — the positive control

**2026-11-02.** Declared test in [`PREMISES.md`](../../PREMISES.md) P5; numbers from
`01_evaluate.json`, `01_brca.tsv`, `01_brca_cells.tsv`.

## Verdict: VALIDATED

**BRCA2, pure BRaVa, `bc` combined: rank 1 of 16,709 genes**, far below the Bonferroni
bar of 2.99e-06, pLOF effect positive in every cell. Park 2021 reported 1.72e-07 at
~11k people; here, at 3,465 cases / 30,467 controls, the best cell is **p = 8.4e-47**.

| cell (BRCA2, `bc` combined) | p | β | case alleles | control alleles |
|---|---:|---:|---:|---:|
| pLOF, MAF ≤ 0.01 | 8.4e-47 | 2.47 | 112 | 119 |
| pDM, MAF ≤ 0.01 | 0.65 | −0.05 | 18 | 179 |
| synonymous, MAF ≤ 0.01 | 0.25 | 0.11 | 219 | 1,752 |

The omnibus prints as `0`: pmbb_hl's `acat` underflows when a cell is below ~1e-17.
Cosmetic for every decision this project makes (the bar is 3e-06), but **report the best
cell p, not the omnibus, for any gene this strong.**

The signal sits where biology says it should: pLOF carries it, pDM does not, synonymous
is flat. The pipeline is not merely producing a small p for BRCA2; it is producing it
from the right variants.

## Secondary (descriptive)

| | BRCA2 | BRCA1 |
|---|---|---|
| `bc` combined | rank 1 | **rank 2**, best cell 3.6e-25 — Park's underpowered gene, now clear |
| `bc` EUR | rank 1 | rank 2, 5e-16 |
| `bc` AFR (792 cases) | rank 1, 5.3e-13 | rank 2, 5.1e-07 |
| `burden_am`, all cohorts | rank 1 | rank 2 |

**The only other Bonferroni hit in `bc` combined is CHEK2** (rank 3, omnibus 1.3e-06),
an established moderate-risk breast cancer gene; it holds in EUR (rank 3) and is absent
in AFR, as expected for a signal carried mostly by European-founder alleles. **PALB2 is
rank 4** (3.7e-05) — next in line but **below** the bar in `bc`; it crosses only in
`bc_crep`. Unprompted recovery of CHEK2, with PALB2 next, is stronger evidence than the
declared test itself.

FDR q < 0.1 adds two genes in `bc` EUR only, `CYP2J2` and `SLC13A5` (q 0.06–0.07), with
no breast cancer prior; read as the expected FDR tail.

## Negative controls: clean

- Synonymous BRCA2 and BRCA1: p 0.18–0.93 in every arm, ranks in the thousands.
- No synonymous gene past either bar in any arm.
- λ is **below** 1 (burden 0.70–0.85, synonymous 0.86–0.97): conservative, not
  inflated. Expected for SPA/Firth on sparse burden counts; the omnibus-λ caveat in
  `01_evaluate.py` applies.

## P6 was wrong about the CREP flag, and the reason matters

Pre-registered expectation: `bc_crep` stronger than `bc`. **It is weaker** — BRCA1 drops
out (best cell 1.7e-04, rank 5, not significant).

| BRCA pLOF, MAF ≤ 0.01 | case alleles | control alleles | β |
|---|---:|---:|---:|
| BRCA2, `bc` | 112 | 119 | 2.47 |
| BRCA2, `bc_crep` | 263 (+151) | **493 (+374)** | 0.81 |
| BRCA1, `bc` | 59 | 62 | 2.41 |
| BRCA1, `bc_crep` | 185 (+126) | **468 (+406)** | 0.38 |

The flag does mark BRCA enrichment — 2,444 women carry 1,057 pLOF alleles across the two
genes. But **most of those carriers are unaffected women who enter as controls**,
consistent with high-risk clinic or cascade-testing recruitment. They contaminate the
control set and attenuate the effect.

So excluding them was right, for the opposite reason to the one written in P4: the
risk was a **false negative** through control contamination, not an inflated p through
case selection.

### What the flag is: the family history says hereditary breast/ovarian risk

The flag is undocumented — the release's own page describes the covariate file as
"batch, PCs, sex, age at consent" and does not mention it. The release's `family_hx`
table (all 70,925 exome-sequenced people) separates the two groups sharply:

| | flag = 0 | flag = 1 |
|---|---:|---:|
| people | 68,093 | 2,832 |
| female | 50% | **91%** |
| any family history recorded | 89% | 60% |
| family hx of breast cancer * | 34.7% | **86.4%** |
| family hx of ovarian cancer * | 18.5% | **50.9%** |

\* among those with any family history recorded.

Mostly women, family histories dominated by the two BRCA-syndrome cancers, a pLOF
burden far above the population, and most carriers unaffected: the profile of a
hereditary breast/ovarian risk clinic. The lower family-history coverage (60% against
89%) suggests a different route into PMBB from routine care.

**Confirmed.** The PMBB team's v3.0 correction notice (email, relayed in the
`pennmed-biobank` Slack channel on 2025-08-20) defines the column:

> set to "1" for individuals whose samples were collected through Penn Medicine's
> Cancer Risk Evaluation Program (CREP). CREP assesses individuals with a personal or
> family history of cancer, known hereditary cancer syndromes, or other clinical signs
> of increased genetic cancer risk. [...] This flag identifies participants whose
> inclusion in PMBB may have involved non-random ascertainment based on increased
> cancer risk. [...] You may consider excluding these individuals in certain analyses,
> particularly those related to cancer GWASs [...]

2,833 samples in v3.0; 2,832 in v4.0. **The primary arm's exclusion is what the PMBB
team recommends**, so `bc` is the standard analysis, not a choice of ours. What the
notice does not say, and this arm adds: in BRCA1/2 the bias runs **toward the null**,
through unaffected carriers entering the controls.

## What this does and does not license

- **Does:** the BRaVa burden pipeline — masks, null model, step 2, dedup, ACAT, bars —
  detects a real rare-variant association at PMBB scale, from the right mask, with clean
  controls. The hearing-loss nulls in `pmbb_hl_brava` are **not** explained by a broken
  pipeline.
- **Does not:** show there was power for hearing loss. BRCA2's carrier OR (~8) in a
  phenotype with 3,465 cases is a large target. Power for HL is
  `pmbb_hl/rare_variant/phase_6`'s question.
- **Does not** validate the ExWAS arm or the hearing-loss phenotype definitions (P7).
- **A lesson that transfers:** ascertainment flags can push signal toward the null
  through the controls. Worth checking whether any HL control set carries enriched
  recruitment of the same kind.
