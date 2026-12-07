# TCOF1 carriers × hearing loss (phecode 389) across PMBB releases

**Question.** Hui et al. 2023 (PLOS Genet) found TCOF1 → degree of hearing loss in PMBB v2. How many
people carry a qualifying TCOF1 variant among HL cases and controls, under Hui's mask and under BRaVa,
in each exome release?

## Pipeline (run from this folder)

| step | script | what |
|---|---|---|
| 01 | `01_hl_labels.py` | Phecode 389 labels per release (map 1.2, rolled up; ≥ 2 dates; PheWAS exclusions 388, 389.x). Reuses the ICD extracts of `../tinnitus_park_codes`. |
| 02 | `02_extract_tcof1.sh` (LSF) | TCOF1 window 5:150,357,538-150,400,408 from the GL pVCF of F17, v2.0, v3.0, v4.0; `norm -a -m-any`. |
| 03 | `03_annotate.sh` (LSF) | ANNOVAR refGene + dbNSFP 4.7a + gnomAD 4.1; gnomAD v2.1.1 per ancestry; v4 release VEP. |
| 04 | `04_masks.py` | Hui and BRaVa masks → `results/tcof1_variant_masks.tsv`. |
| 05 | `05_carriers.py` | Carriers × labels → `results/tcof1_carriers_by_mask.tsv`; cohort MAF → `results/tcof1_cohort_maf.tsv`. |
| 06 | `06_plot_counts.py` | `results/tcof1_carriers_counts.png`. |

Python: `/appl/python-3.12/bin/python3`.

## Phenotype: phecode 389, not Hui's

Hui's case definitions are audiogram-based: HL_needAud, and degree of HL 0–4. They exist for v2 only.
Phecode 389 gives the same definition in every release, but it differs from Hui's in two ways:
- It includes tinnitus (389.4) through the rollup. 459 of the 7,691 v4 cases have tinnitus as their only 389.x code.
- It is binary, so it cannot weight severe cases the way degree of HL does.

| | F17 | v2.0 | v3.0 | v4.0 |
|---|--:|--:|--:|--:|
| cases | 477 | 2,704 | 5,456 | 7,691 |
| controls | 8,346 | 38,723 | 47,986 | 58,316 |

## Masks

- **hui_pLOF**: ANNOVAR refGene `splicing`, or exonic frameshift / stopgain. gnomAD exome AFR and NFE must both be < 0.1%.
- **hui_missense**: nonsynonymous SNV with REVEL > 0.6. There is no gnomAD filter, as in Daniel's `only_func_cats_to_include.py`.
- **Cohort MAF**: both Hui masks also need cohort MAF < 1% in the release (the headline degree-HL run).
- **brava_\***: same rules as `../znf175_carriers`.

**Positive control.** All 8 TCOF1 variants in Daniel's v2 carrier file (`data/PMBB_Exome/TCOF1`) are matched, and all 8 pass hui_pLOF_missense.

## Result (2026-11-18)

| mask | | F17 | v2.0 | v3.0 | v4.0 |
|---|---|--:|--:|--:|--:|
| Hui pLOF + missense | carrier cases | 0 | 3 | 3 | 3 |
| | carrier controls | 3 | 8 | 18 | 22 |
| BRaVa pLOF + pDM | carrier cases | 1 | 16 | 31 | 46 |
| | carrier controls | 38 | 218 | 297 | 369 |
| BRaVa + AM | carrier cases | 1 | 21 | 42 | 60 |
| | carrier controls | 57 | 325 | 409 | 506 |

These are counts only: no test, no covariates.

## Burden test (07–08)

| step | script | what |
|---|---|---|
| 07 | `07_model_input.py` | Labels + covariates + TCOF1 burden → `data/model/model_<rel>.tsv`. Copy of `../znf175_burden/scripts/02_model_input.py`; the F17 PCA, ancestry and KING are reused from `../znf175_burden/data/pca`. |
| 08 | `08_firth.R` | Same model as ZNF175: one Firth model on EUR+AFR, `y ~ burden + anc + anc:(age, age², sex, PC1–10)`, penalised-LR p. Also a CMH exact check and ACAT for BRaVa. `/appl/R-4.5/bin/Rscript scripts/08_firth.R`. |
| 09 | `09_plot_counts_stats.py` | `results/tcof1_burden_counts_stats.png`: carriers with OR (95% CI), p and ACAT p per release and mask. |

These covariates are not Hui's. Hui used 4 or 20 PCs, all ancestries, and degree of HL on a linear model. Here they are kept
identical to the ZNF175 test, so the two genes can be compared.

Result (2026-11-18), primary model; carrier cases / carrier controls in the model population:

| release | cases / controls | Hui pLOF+missense | p (OR, 95% CI) | BRaVa ACAT | BRaVa + AM ACAT |
|---|--:|--:|--:|--:|--:|
| Freeze17 | 449 / 7,913 | 0 / 3 | 0.60 | 0.68 | 0.38 |
| v2.0 | 2,469 / 35,026 | 2 / 8 | 0.053 (5.3, 0.98–20) | 0.87 | 0.59 |
| v3.0 | 4,925 / 42,808 | 2 / 17 | 0.80 (1.1, 0.30–2.7) | 0.39 | 0.19 |
| v4.0 | 6,817 / 51,276 | 3 / 22 | 0.98 (1.0, 0.32–2.2) | 0.68 | 0.42 |

No scheme's p (Hui, BRaVa ACAT, BRaVa + AM ACAT) is below 0.05 in any release. The one exception among
sub-masks is hui_pLOF alone in v2: p = 0.049, with 2 carrier cases.
The only near-signal is in v2, the release Hui used, and it is gone by v3, as with ZNF175.
In F17 the Hui OR (1.6) has 0 carrier cases: it is Firth's +0.5 correction, not an effect.
The BRaVa ORs sit at or below 1 throughout.
