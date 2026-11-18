# Pre-registered premises — a positive control for the BRaVa burden pipeline

**Written 2026-11-02, before anything ran.** Nothing in this file was chosen after
seeing a result.

## Why this exists

`pmbb_hl_brava` produced no significant gene in any arm. A null from a pipeline that has
never found anything is uninterpretable: it is equally consistent with "there is nothing
to find" and with "this pipeline cannot find things". The synonymous control rules out
false positives; nothing yet rules out **false negatives**.

The test: run the same pipeline on a phenotype whose answer is known, in the same
biobank, and check that it recovers that answer.

## P1 — the reference result

**Park et al. 2021, *Nat Med*** (`docs/papers/nihms-1768013.pdf`), PMBB, ~11k exomes,
pLOF gene burden against phecodes — the same paper that reports ZNF175 → tinnitus.

| gene | phecode | discovery p | Park's reading |
|---|---|---:|---|
| **BRCA2** | Breast cancer | **1.72e-07** | positive control, replicated in 4 biobanks (Table 2) |
| **BRCA1** | Breast cancer | 1.29e-04 | "did not meet our significance threshold, due to power" (p. 4) |

The original proposal named BRCA1. **Park's positive control is BRCA2**; BRCA1 is
reported in the text as underpowered. Both are tested here, with BRCA2 as the declared
primary.

## P2 — what is inherited, unchanged

The point is to validate **this** pipeline, so everything that is not the phenotype is
read from where `pmbb_hl_brava` read it, not rebuilt.

| | source |
|---|---|
| masks | `pmbb_hl_brava/phase_4/data/{masks,masks_am,syn}_by_chrom` — the split files step 2 actually read |
| genotypes | `elena/rarevariant_geneburden/plink_deduplicated/chr*_deduplicated` |
| GRM | combined `elena/.../ALL.common_ldpruned`; EUR/AFR `pmbb_hl/rare_variant/phase_3/data/grm` |
| PCs | release `exome_PC*`, 11 / 15 / 16 — the same counts |
| SAIGE | 1.5.0 container, identical step 1 and step 2 flags |
| combination | `acat` imported from `pmbb_hl/rare_variant/phase_4/scripts/04_merge_results.py`; same dedup key, same bars |

**What differs, necessarily:** the cohort and therefore the null model.

## P3 — the phenotype

| | rule |
|---|---|
| sample | **women only** (`sequenced_gender == Female`). Male breast cancer is 57 people; mixing sexes would make SEX a near-perfect predictor and adds nothing to a validation |
| cases | phecode 1.2 `174.1` or `174.11` (female breast cancer), on **≥ 2 distinct dates** — Park's phecode system and the project's two-date rule |
| controls | women with **no** `174.x` on any date and absent from the release's breast tumour registry (`cancer_brca`) |
| excluded | one-date cases; `174.2`/`174.3`-only; registry-only |
| covariates | AGE, AGE2, Batch, PCs. **SEX dropped** — it is constant |

Phecode 1.2, not phecodeX, because that is what Park used; the comparison is to that
paper.

## P4 — ascertainment, and the two arms it creates

The release flags **2,832** people `crep_highrisk_flag = 1`; **1,018** of them carry the
breast cancer phecode. The name points to recruitment through a hereditary cancer risk
programme. **This is an inference from the column name, not confirmed** — to be checked
with the PMBB team.

If the reading is right, these people are enriched for BRCA carriers *by selection*, and
a control that passes because of them validates the recruitment, not the pipeline.

| arm | sample | cohorts | role |
|---|---|---|---|
| `bc` | `crep_highrisk_flag == 0` | combined · EUR · AFR | **primary** |
| `bc_crep` | everyone | combined | sensitivity — how much the flag moves the result |

## P5 — the declared test, and what counts as "validated"

Fixed now, because "the pipeline works" is easy to rationalise afterwards.

**Primary:** BRCA2, pure BRaVa mask set (`burden`), `bc` combined. The pipeline is
validated if BRCA2's omnibus p is **below that arm's Bonferroni bar** (0.05 / genes
tested), with positive effect on the pLOF cells.

| outcome | reading |
|---|---|
| BRCA2 below the bar | **validated**. The pipeline can detect a real moderate-effect rare-variant association at PMBB scale |
| BRCA2 above the bar | **not validated.** Every null in `pmbb_hl_brava` must then be re-described as possibly a power or pipeline failure, as prominently as the null itself |

**Secondary, descriptive, cannot rescue a primary failure:**

- BRCA1 against the same bar — Park lacked power; v4 has ~3× the women
- BRCA2/BRCA1 under `burden_am`, in EUR and AFR, and in `bc_crep`
- the rank of BRCA2 and BRCA1 exome-wide
- which cell (mask × MAF) drives the omnibus — expected: `pLOF`

**Negative controls, expected flat:**

- the synonymous mask for BRCA1 and BRCA2 — **not** below the bar. If synonymous BRCA2
  is significant, the signal is LD with pathogenic alleles or a structural artefact, and
  the primary result is not interpretable either
- exome-wide synonymous λ near 1, and no synonymous gene past either bar

## P6 — expected

Both genes below the bar in `bc` combined, BRCA2 most strongly. A pre-run count gives
4,471 women with `174.x` on ≥ 2 dates, of whom ~3,500 are not CREP-flagged — about 3×
Park's discovery sample; carrier frequency of pLOF is ~0.1–0.3% per gene, ORs in the
5–10 range. A failure here would be surprising, which is what
makes it a useful test.

**Expected from the sensitivity arm:** `bc_crep` stronger than `bc`. If it is not, the
flag means something other than what its name suggests.

## P7 — what this cannot say

- **It validates detection of a strong effect, not of a weak one.** BRCA2 is a large
  effect in a common disease. Hearing-loss genes in `pmbb_hl_brava` are expected to be
  rarer and weaker; passing here shows the machinery works, not that it had power there.
  `pmbb_hl/rare_variant/phase_6` is where power for hearing loss is answered.
- **It does not validate the ExWAS arm.** Pathogenic BRCA alleles are far below
  MAF 0.01; the common-variant arm needs its own control, deferred by decision on
  2026-11-02.
- **It does not validate the hearing-loss phenotype.** Cohort construction is the one
  part not shared.
