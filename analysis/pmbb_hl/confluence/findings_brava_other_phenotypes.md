# BRaVa and BRaVa + AlphaMissense on bilateral HL and tinnitus

*Backup page for `hl_pmbb_v4_results_w_brava.md`. That page reports the BRaVa arms on
**broad** hearing loss only. This one answers "where are the other two phenotypes?"*

**Run on 2026-10-29.** Bilateral HL and tinnitus, three cohorts, three annotations,
three MAF cutoffs, plus the synonymous control for all six cells — 396 SAIGE-GENE+
step-2 tasks. Recorded in `pmbb_hl_brava/PREMISES.md`, addendum 2026-10-29.

---

## The answer in one line

**Nothing reaches a bar in any of the 18 burden arms** — 0 hits at Bonferroni, 0 at
FDR q = 0.10 — and the ClinGen enrichment that exists on broad does not appear on
either of these phenotypes under any annotation.

> **SAY —** *"We ran them. Bilateral and tinnitus are empty under BRaVa, under
> BRaVa plus AlphaMissense, and under our own annotation. They were empty before we
> changed the mask, and changing the mask did not make them less empty."*

---

## 1 · Why these arms were out of the original scope

Not an oversight, and worth saying in that order. `PREMISES.md` P3 fixed the BRaVa scope
at broad **before** the run, because broad was the only phenotype carrying a ClinGen
enrichment under our own annotation — and a robustness test needs something to be robust
about. Under our annotation, bilateral and tinnitus gave **0 ClinGen genes in the top 50
in all six cohort cells**, against 0.26 expected.

That is a defensible scope. It is also an obvious asymmetry on the page, because the
replication arm reports three phenotypes right next to it. Hence this table.

---

## 2 · Does anything reach a bar? No.

`short by` = how many times larger the smallest omnibus *p* is than the Bonferroni bar
it had to beat. The bar differs per annotation because each tests a different number of
genes.

| phenotype | cohort | annotation | genes | best gene | min *p* | short by | min *q* |
|---|---|---|---:|---|---:|---:|---:|
| bilateral | combined | ours | 17,941 | `PCBD1` | 2.06e-05 | 7× | 0.239 |
| bilateral | combined | BRaVa | 16,736 | `MCC` | 5.15e-05 | 17× | 0.861 |
| bilateral | combined | BRaVa + AM | 16,763 | `MCC` | 5.15e-05 | 17× | 0.751 |
| bilateral | EUR | ours | 17,921 | **`FBXO25`** | **6.33e-06** | **2.3×** | **0.113** |
| bilateral | EUR | BRaVa | 16,688 | `SIPA1L2` | 9.66e-05 | 32× | 0.619 |
| bilateral | EUR | BRaVa + AM | 16,733 | `CSE1L` | 6.99e-05 | 23× | 0.716 |
| bilateral | AFR | ours | 17,778 | `IGSF9` | 1.46e-05 | 5× | 0.259 |
| bilateral | AFR | BRaVa | 16,388 | `ACD` | 5.85e-05 | 19× | 0.742 |
| bilateral | AFR | BRaVa + AM | 16,566 | `ACD` | 3.93e-05 | 13× | 0.652 |
| tinnitus | combined | ours | 17,940 | `CTNNA3` | 1.91e-05 | 7× | 0.343 |
| tinnitus | combined | BRaVa | 16,738 | `DBH` | 2.91e-05 | 10× | 0.277 |
| tinnitus | combined | BRaVa + AM | 16,763 | `CELF6` | 3.72e-05 | 13× | 0.505 |
| tinnitus | EUR | ours | 17,923 | `FXYD3` | 6.75e-05 | 24× | 0.712 |
| tinnitus | EUR | BRaVa | 16,691 | `TNFRSF10C` | 8.61e-05 | 29× | 0.737 |
| tinnitus | EUR | BRaVa + AM | 16,736 | `TNFRSF10C` | 8.92e-05 | 30× | 0.648 |
| tinnitus | AFR | ours | 17,777 | `POLD1` | 4.11e-05 | 15× | 0.496 |
| tinnitus | AFR | BRaVa | 16,387 | `TRMT13` | 5.88e-05 | 19× | 0.634 |
| tinnitus | AFR | BRaVa + AM | 16,562 | `KCNJ4` | 1.20e-04 | 40× | 0.829 |

**The closest anything comes is `FBXO25`, bilateral EUR, 2.3× short — and it is under
OUR annotation, not BRaVa's.** Both BRaVa masks push it *further* away: its cohort's
best gene moves to 32× and 23× short. BRaVa does not rescue `FBXO25` and does not
produce a competitor to it.

> **SAY, if `FBXO25` comes up —** *"It is the closest thing we have to a result and it
> is 2.3× short of its own bar. Re-annotating to the BRaVa standard does not help it.
> That is the same answer we give about every gene on this page: more cases, not more
> masks."*

The top gene changes almost completely between annotations. In only three of the six
cells does any gene stay top under two of the three masks (`MCC`, `ACD`, `TNFRSF10C` —
each time the two BRaVa masks agreeing with each other, which differ by one rule), and
**no gene is top under all three anywhere.** At these ranks that is expected and is not
informative: it is the same fragility §7 of the main page argues from, which is that a
handful of swapped alleles moves a *p* at the top of a null list by an order of
magnitude.

---

## 3 · Do known deafness genes cluster at the top? No.

Same hypergeometric as the declared test: of the 91–93 ClinGen Definitive/Strong genes
tested, how many land in the top 50, and how surprising is that?
`expected = depth × (ClinGen genes tested / genes tested)` ≈ **0.26–0.28** in every arm.

Only **4 of the 18 arms** put even one listed gene in a top 50:

| phenotype | cohort | annotation | in top 50 | expected | *p* | which |
|---|---|---|---:|---:|---:|---|
| bilateral | combined | BRaVa | 1 | 0.27 | 0.24 | `CEACAM16` |
| bilateral | combined | BRaVa + AM | 1 | 0.27 | 0.24 | `CEACAM16` |
| bilateral | AFR | BRaVa | 1 | 0.28 | 0.25 | `GJB3` |
| bilateral | AFR | BRaVa + AM | 1 | 0.28 | 0.24 | `GJB3` |

The other 14 arms are 0. A count of 1 against 0.26 expected at *p* = 0.24 is **what
chance looks like**, not a weak signal — about a quarter of such arms should show one.

### The contrast with broad is the actual finding

Same mask, same pipeline, same people, different phenotype:

| phenotype | pure BRaVa | BRaVa + AM |
|---|---|---|
| **broad**, combined | **5** in top 50, *p* = 7.83e-06 | **3**, *p* = 2.60e-03 |
| bilateral, combined | 1, *p* = 0.24 | 1, *p* = 0.24 |
| tinnitus, combined | 0, *p* = 1.00 | 0, *p* = 1.00 |

> **SAY —** *"The enrichment is specific to the broad phenotype, and it is specific to
> it under all three annotations. That is the opposite of an annotation artefact — if
> our mask were manufacturing the signal, the mask would carry it into the other
> phenotypes too. It does not."*

---

## 4 · The control, which is the part that matters here

BRaVa category 4: synonymous variants with SpliceAI < 0.2. No predicted consequence, so
it must not rank deafness genes. AlphaMissense does not touch this mask, so one control
serves both BRaVa arms.

| phenotype | cohort | best gene | min *p* | short by | min *q* | ClinGen in top 50 |
|---|---|---|---:|---:|---:|---:|
| bilateral | combined | `TMEM150B` | 6.86e-05 | 23× | 0.432 | 0 |
| bilateral | EUR | `TMEM150B` | 1.52e-05 | 5× | 0.254 | 0 |
| bilateral | AFR | `TSPEAR` | 3.62e-05 | 12× | 0.475 | 0 |
| tinnitus | combined | `CASP14` | 7.74e-05 | 26× | 0.515 | 0 |
| tinnitus | EUR | `CISD1` | 7.69e-05 | 26× | 0.796 | 0 |
| tinnitus | AFR | `PTPN14` | 1.09e-05 | 4× | 0.136 | 0 |

**0 hits and 0 ClinGen genes in the top 50 across all six control arms.**

I ran the control for these phenotypes specifically — it already existed for broad —
because it is the only thing that separates *no signal* from *no power to produce one*.
And it earned its place:

> **SAY, and this is the strongest line on the page —** *"In tinnitus AFR the
> synonymous control comes closer to its bar than any of the three real masks do: 3.6×
> short against 14.6×. A control that outperforms the test is exactly what no signal
> looks like. The top of these lists is noise, and we can show it rather than assert
> it."*

---

## 5 · What this does and does not say

**It does not change the declared test.** `PREMISES.md` P5 names pure BRaVa on broad
combined, ClinGen Definitive/Strong in the top 50. That test is computed, reported and
closed at *p* = 7.83e-06. Everything on this page is **descriptive**, and a small *p*
appearing in one of these tables would be a hypothesis generated after seeing other
results — not a finding, and labelled as one wherever it appeared.

**Read across a row, not down a column.** Within one phenotype and cohort the people,
the covariates, the GRM and the null model are identical across all three annotations —
the null models were fitted once in `pmbb_hl` and reused byte-for-byte — so only the
mask can explain a difference. **Across phenotypes nothing is controlled:** the cohorts
differ in size, case count and case fraction, so a smaller *p* under bilateral than
under tinnitus is not evidence about which phenotype is better.

| phenotype | cohort | N | cases | case fraction |
|---|---|---:|---:|---:|
| bilateral | combined | 53,910 | 3,164 | 5.9% |
| bilateral | EUR | 40,143 | 2,547 | 6.3% |
| bilateral | AFR | 10,539 | 490 | 4.6% |
| tinnitus | combined | 53,605 | 2,859 | 5.3% |
| tinnitus | EUR | 39,724 | 2,128 | 5.4% |
| tinnitus | AFR | 10,641 | 592 | 5.6% |

**The BRaVa masks test ~1,200 fewer genes** (16.4–16.8K vs 17.8–17.9K). LOFTEE
high-confidence is stricter than our term matching, so some genes lose every qualifying
variant and drop out of the test entirely. Same effect already reported for broad.

---

## 6 · Where the numbers come from

| | |
|---|---|
| step 2 | `pmbb_hl_brava/phase_4/scripts/07_saige_step2_other_phenos.bsub` (396 tasks) |
| null models | `pmbb_hl/rare_variant/phase_4/results/step1/` — reused, not refitted |
| merge / ACAT | `pmbb_hl_brava/phase_4/scripts/03_merge_results.py`, importing `acat` from `pmbb_hl` |
| tables | `pmbb_hl_brava/phase_5/scripts/05_other_phenotypes.py` |
| full output | `pmbb_hl_brava/phase_5/results/05_other_phenotypes.md` and `.json` |
| scope record | `pmbb_hl_brava/PREMISES.md`, addendum 2026-10-29 |

Two of the 396 tasks died with exit 255 and unknown CPU time — the transient node abort
this cluster has thrown several times — and were resubmitted. The merge refuses to run
on a partial chromosome set, so it would not have produced a 21/22 table.
