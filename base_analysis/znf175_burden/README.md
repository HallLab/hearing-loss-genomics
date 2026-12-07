# ZNF175 × tinnitus (389.4): gene-burden test per PMBB release and mask scheme

**Question.** With Park's tinnitus labels (`../tinnitus_park_codes`) and the ZNF175 carriers per mask
(`../znf175_carriers`), does a covariate-adjusted burden test find a signal, under Park's mask and under
BRaVa, in each release?

## Model (Park et al. 2021, Methods / Table S1 legend)

- **Covariates:** logistic regression adjusted for age, age², sex, PC1–10.
- **Ancestry:** EUR and AFR only, related pairs (closer than 3rd degree) removed.
- **Burden:** additive, the number of qualifying ZNF175 alleles per person.
- **Firth's penalised likelihood:** Park reports it alongside exact logistic regression.

**One deliberate change: the p-value.** Park meta-analyses EUR and AFR. Here **one Firth model** covers
EUR+AFR, with an ancestry-specific intercept and ancestry-specific covariate effects
(`y ~ burden + anc + anc:covariates`), and the p comes from the **penalised likelihood ratio**.

Reason: with ~0.2% carriers, Firth's penalty behaves like adding 0.5 to each cell and pulls the OR
up. In v4 EUR, 4 brava_pLOF carriers with 0 cases give OR 2.3. A Wald meta-analysis of those betas
gave p = 0.047 for park_pLOF in v4, where the per-stratum PLR p values are 0.11 (EUR) and 0.39 (AFR).

**Cross-check:** the exact Cochran–Mantel–Haenszel test, carrier × case stratified by ancestry, with
no covariates. It is in `results/znf175_burden_by_mask.tsv`.

**Mask schemes**
- **Park:** park_pLOF, one test.
- **BRaVa:** Cauchy/ACAT of pLOF, pDM and pLOF+pDM.
- **BRaVa + AM:** Cauchy/ACAT of the same three categories with AlphaMissense added to pDM.

## Pipeline

| step | script | what |
|---|---|---|
| 01 | `01_f17_pca.sh` (LSF) | Freeze17 ships no PCA, ancestry or relatedness, so this builds all three. Common SNPs, LD-pruned (17,567) → F17 PCA (20 PCs). Joint PCA with labelled v4 exomes (6,048 shared SNPs) gives ancestry. KING 0.0884 gives the unrelated set. |
| 02 | `02_model_input.py` | Labels + covariates + per-mask allele counts → `data/model_<rel>.tsv`. F17 ancestry = kNN (k = 15, ≥ 80% agreement) against v4's HapMap3-based classes. Gives EUR 8,738 / AFR 2,241, against Park's 8,198 / 2,172 after QC. |
| 03 | `03_firth.R` | Firth (logistf, R 4.5) per stratum and joint; CMH exact; ACAT. |
| 04 | `04_plot_counts_stats.py` | `results/znf175_burden_counts_stats.png`: carriers among cases/controls per release, with OR (95% CI), p and ACAT p. |
| 05 | `05_plot_acat_components.py` | `results/znf175_burden_acat_components.png`: the p of each BRaVa component (pLOF, pDM, pLOF+pDM) next to their ACAT. |

**Frequency cut.** Each mask uses one gnomAD-based cut: Park ≤ 0.1% in gnomAD v2 AFR and NFE; BRaVa ≤ 1%
max continental AF in gnomAD v4. Unlike SAIGE-GENE+ in `analysis/pmbb_hl_brava`, there are no
cohort-MAF bins (0.01% / 0.1% / 1%). They were left out on purpose: with 4–8 carrier cases, splitting
by bin would only move K700fs (v4 MAF ≈ 0.027%) in or out of the strictest bin.

Covariate sources:
- **v2/v3/v4:** the release's exome PCs, Class and 3rd-degree-unrelated list.
- **Age:** v2 Age_at_Enrollment; v3/v4 sample_age; F17 2020 − birth year (no sample date ships).

## Result (2026-11-17)

p from the primary model (Firth EUR+AFR, penalised LR):

| release | cases / controls | carrier cases (Park) | **Park pLOF** | **BRaVa (ACAT)** | **BRaVa + AM (ACAT)** |
|---|--:|--:|--:|--:|--:|
| **Freeze17** | 120 / 7,913 | 4 | **2.4e-5** (OR 23, 95% CI 6.7–67) | **5.3e-6** | 0.018 |
| v2.0 | 770 / 35,026 | 5 | 0.0097 (OR 4.0, 1.5–8.8) | 0.021 | 0.33 |
| v3.0 | 1,632 / 42,808 | 6 | 0.17 (OR 1.9, 0.75–3.8) | 0.29 | 0.92 |
| v4.0 | 2,279 / 51,276 | 8 | 0.10 (OR 1.9, 0.87–3.6) | 0.36 | 0.68 |

The BRaVa components and the Park missense masks are in `results/znf175_burden_side_by_side.tsv`.
In every release, the BRaVa ACAT is driven by pDM. Every F17 carrier-case is a LOFTEE LC truncation,
and brava_pLOF (HC) has 0 carrier cases throughout.

## Reading

1. **Freeze17 reproduces a strong signal, but not Park's.** p = 2.4e-5 with 4 carrier-cases, against
   Park's 3.24e-10 with a reported 8. It does not pass an exome-by-phenome-wide bar (~1,518 genes ×
   1,000 phecodes ≈ 3e-8).
2. **It decays with every release.**
   - Freeze17: 2.4e-5.
   - v2: 1e-2.
   - v3/v4: ~0.1–0.2.
   The carrier-cases grow only from 4 to 8 while the cases grow from 120 to 2,279, the classic
   winner's-curse pattern. v2–v4 contain the Freeze17 people, so even this is not independent
   evidence. Without them, the later releases would be weaker still.
3. **BRaVa does not rescue it.** BRaVa ACAT follows Park's mask in each release (strong in F17, gone by
   v3). Adding AlphaMissense dilutes it. In AFR the AM-pDM carriers lean towards controls.
4. **Why v4 looks stronger here than with Fisher (OR 1.9 vs 1.05).** Restricting to EUR/AFR removes
   carrier controls of other ancestries. E40fs is common in EAS, so the crude control rate was
   inflated. The adjusted v4 OR is above 1 but not significant (p = 0.10; CMH exact 0.18).

## Caveats

- Firth's estimates are biased upward when carriers are this rare; read the ORs as upper-leaning.
  The p values (penalised LR) and the CMH exact test agree in direction and rank.
- The F17 PCs and ancestry are our own construction, not Park's. Freeze17 has no ancestry file.
- F17 age is age in 2020, not age at sampling.
- Not a SAIGE result: no GRM, related pairs are dropped instead. The v4 SAIGE run in
  `analysis/pmbb_hl_brava` (different phenotype, phecodeX) gives omnibus p 0.25–0.74 for ZNF175 ×
  tinnitus, consistent with this.
