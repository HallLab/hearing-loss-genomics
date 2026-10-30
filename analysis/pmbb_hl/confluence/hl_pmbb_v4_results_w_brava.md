# Hearing loss in PMBB v4 — results, with the BRaVa annotation arm

**Hall Lab × Epstein Lab · PMBB-Release-2026-4.0 · October 2026**
Andre Rico · two analyses × three phenotypes × three cohorts = **18 cells**,
plus a second annotation of the broad arm to the **BRaVa** standard

> This supersedes `hl_pmbb_v4_results` and adds one thing: the whole broad analysis
> re-run under a different variant annotation. It changes no conclusion and sharpens
> one — see §6.

---

> ### How to use this page
>
> **Lines marked `SAY` are the talk.** Read only those, in order, and you have delivered
> the whole thing in about ten minutes. Nothing else needs to be spoken.
>
> **Sections marked `BACKUP` are for questions.** Do not present them. Each one names
> the question it answers, so you can jump straight there.
>
> Every number on this page is read from the file that produced it. Source paths are at
> the bottom.
>
> **What is new since `hl_pmbb_v4_results`:** the BRaVa annotation arm, in §3 (what it
> is), §5 (the figure now has 27 cells, and the broad results appear under both annotations) and **§6, where it matters** — the enrichment
> survives a different annotation, and three of the five genes change.

---

## 1 · The answer, before the detail

> **SAY —** *"We ran both analyses, on three phenotypes, in three cohorts. Eighteen
> cells — twenty-seven once you count the original run and the BRaVa annotation of the
> broad arm. Nothing is significant in any of them, and we can now say exactly why and
> exactly what would change it."*

> **SAY —** *"Three things came out of it that are worth your time: the pipeline
> demonstrably works, the limit is the cohort and not the method, and the hypothesis
> this project started from does not survive."*

**Nothing is significant — here is how close each analysis got.** The two are reported
separately because they count different things: a gene against a Bonferroni bar over
genes, a variant against the genome-wide convention.

| | best result | its bar | short by |
|---|---|---:|---:|
| **Rare-variant burden** | `FBXO25`, bilateral EUR, p = 6.33e-06 | Bonferroni `0.05 / 17,921 genes` = 2.79e-06 | **2.3×** |
| **Common-variant ExWAS** | `7:158133844:C:T`, bilateral AFR, p = 7.67e-07 | genome-wide `5e-8` | **15×** |

And the three things worth taking away:

| | |
|---|---|
| **The pipeline finds real biology** | known deafness genes cluster at the top, p = 5.9e-06, and that has now survived four attempts to break it — including a different annotation standard |
| **But not any particular gene** | under BRaVa's annotation the enrichment holds and **three of the five genes change**. The finding is about the ranking, and now we can show it |
| **The limit is the cohort** | the median gene carries **five** rare alleles among the cases |
| **The origin hypothesis fails** | `ZNF175` reaches nothing, and not for lack of coverage |

---

## 2 · What we ran

**Figure:** `synthesis/figures/pipeline.png`

> **SAY —** *"Three phenotypes, built by one script, so they share a control set by
> construction rather than by coincidence."*

| cohort | HL broad | bilateral sensorineural | tinnitus |
|---|---|---|---|
| | *tested / cases* | *tested / cases* | *tested / cases* |
| combined | 57,498 / 6,752 | 53,910 / 3,164 | 53,605 / 2,859 |
| EUR | 42,779 / 5,183 | 40,143 / 2,547 | 39,724 / 2,128 |
| AFR | 11,334 / 1,285 | 10,539 / 490 | 10,641 / 592 |

**Controls: 50,755** in every arm — no ear evidence from any source.

> **SAY —** *"Every bilateral case is also a broad case, and the script refuses to run if
> that ever stops being true. Tinnitus is different — it is not a kind of hearing loss,
> so it overlaps rather than nests. Sixty-six percent."*

### BACKUP · *"Why is tinnitus not nested like the other one?"*

A person can have tinnitus without hearing loss. Running the nesting assertion over it
would have stopped the pipeline on a correct cohort, so the check is scoped to the pair
it describes and the tinnitus relation is measured instead.

| | | |
|---|---:|---|
| tinnitus cases | 2,859 | |
| also broad cases | **1,885** | 66% |
| not broad cases | 974 | |
| …no hearing-loss evidence at all | 581 | tinnitus and nothing else |
| …hearing loss on one date only | 393 | below the two-date rule |

**Consequence:** no comparison between tinnitus and a hearing-loss arm is independent.
Two thirds of the cases and *all* the controls are the same people.

### BACKUP · *"Why read the OMOP `observation` table?"*

PMBB v4 moved the standard tinnitus ICD codes (388.3x, H93.1x) out of the phecode
files. Those keep 3,016 of 28,110 tinnitus events; the other **25,094 exist only in
`observation`**. An arm built on the phecode files alone would miss 89% of its own
phenotype — and a control set built without that source silently contains tinnitus
patients.

---

## 3 · What a burden test is actually testing

> **SAY —** *"Each gene gets up to nine tests — three annotation masks crossed with
> three frequency ceilings — and those nine are combined into one p-value per gene."*

> ℹ **Three annotations appear in this section, in order.** Everything down to *"The
> masks reproduce the first pass"* is **our own** — the replication annotation, the one
> every result in §5 through §9 is built on unless a column says otherwise. The BRaVa
> and BRaVa + AlphaMissense masks start after that and are used only in §6.

### 3a · Our masks — the replication annotation

| mask | definition | genes |
|---|---|---:|
| `pLOF` | seven exact consequence terms, **or** any other splice annotation with `SpliceAI ≥ 0.2` | 17,841 |
| `pDM` | AlphaMissense pathogenic / likely pathogenic, **or** max REVEL ≥ 0.5 | 17,623 |
| `pLOF_pDM` | the union, `pLOF` taking precedence | 17,945 |

> **SAY —** *"We corrected three defects in how those masks were built. None of them
> rescues a result — nothing is significant with the corrections or without them. They
> are what makes the gene list defensible, which is a different claim and the one worth
> making."*

### BACKUP · *"What were the three corrections?"* — our masks

| | count | what it fixes |
|---|---:|---|
| rows dropped, not `protein_coding` | 71,443,642 | the original gene set carries 651 antisense, 88 LINC and 14 microRNA genes. Its top burden gene in two of three cohorts was `TMC3-AS1`, an antisense lncRNA |
| splice annotations rejected by the `SpliceAI` gate | 2,780,725 | `"splice"` was matched as a substring, admitting three `IMPACT=LOW` terms unconditionally. The gate the original analysis plan specifies was never applied — it removes about **87%** of what substring matching lets through |
| `pDM` recovered from REVEL | 1,366,320 | VEP's multi-valued REVEL entries were coerced to `NaN`, dropping about three quarters of `pDM`. Found by Nikki Palmiero, 2026-10-05 |

The masks reproduce the first pass **md5-identical** on all three files, from a
restructured implementation — which is the evidence the restructuring introduced
nothing.

---

### 3b · The other two annotations — BRaVa, and BRaVa + AlphaMissense

**Everything above this line is our own mask. Everything below is a different
annotation of the same genotypes**, built to compare against rather than to replace it.

> **SAY —** *"We also built the whole thing a second time, to the BRaVa standard — the
> annotation the biobank consortia use. It is not a correction of ours; it is a
> different set of choices, and the two masks agree about less than you would guess."*

| mask | genes ours | genes BRaVa | Jaccard vs ours | genes BRaVa + AM | Jaccard vs ours |
|---|---:|---:|---:|---:|---:|
| `pLOF` | 17,841 | 15,726 | **0.52** | 15,726 | **0.52** |
| `pDM` | 17,623 | 16,603 | **0.26** | 16,716 | **0.51** |
| `pLOF_pDM` | 17,945 | 16,755 | **0.44** | 16,777 | **0.64** |

**AlphaMissense is most of the gap.** Adding it back to BRaVa's gates nearly doubles the
`pDM` agreement with our own mask — **0.26 to 0.51** — and the share of shared genes with
**no variant in common** falls from 10.3% to 1.3%. `pLOF` does not move at all, which is
the check that the flag changed only what it was meant to.

Per gene — what a burden test actually sees — the median `pDM` Jaccard goes from
**0.23** against pure BRaVa to **0.54** against BRaVa + AM.

> **SAY —** *"And notice what that does not buy. BRaVa-plus-AlphaMissense agrees with
> our mask twice as well as pure BRaVa does — and in section six it finds fewer ClinGen
> genes in the top fifty, not more. Agreeing with us is not the same as working better."*

> **SAY —** *"And this is the table I would spend a minute on, because masks are
> where a burden analysis is actually decided. Read it by evidence, not by mask — each
> row is one piece of information about a variant, and the cell says which mask it ends
> up in on each side."*

**Read it by ingredient, not by mask** — that is where the two pipelines actually
differ. Each row is one piece of evidence about a variant, and the cell says which mask
it lands in.

| evidence | ours | BRaVa | BRaVa + AM |
|---|---|---|---|
| seven exact LoF consequence terms | → **`pLOF`** | — LOFTEE decides instead | — |
| LOFTEE **HC** | not used | → **`pLOF`** | → `pLOF` |
| LOFTEE **LC** | not used | → **`pDM`** | → `pDM` |
| **`SpliceAI ≥ 0.2`** | → **`pLOF`** (rescues splice terms) | → **`pDM`** | → `pDM` |
| **AlphaMissense P/LP** | → **`pDM`** | **not used** | → **`pDM`** ← the only change |
| REVEL | **≥ 0.5** → `pDM` | **≥ 0.773** → `pDM` | ≥ 0.773 → `pDM` |
| CADD | **not used** | **≥ 28.1** → `pDM` | ≥ 28.1 → `pDM` |
| transcripts read | **all rows**, max REVEL across them | **MANE Select**, else canonical | MANE Select, else canonical |
| frequency filter | internal MAF, applied at test time | **gnomAD broad-ancestry AF ≤ 0.01** | gnomAD AF ≤ 0.01 |
| | | | |
| **`pDM` mask size** | **890,332** | **730,092** | **1,050,509** |
| **`pLOF_pDM` mask size** | **1,340,936** | **968,989** | **1,289,406** |

**The third column changes one row and nothing else.** Adding AlphaMissense to BRaVa's
gates brings **320,417** variants into `pDM` that none of its predictors reach — `pDM`
grows **44%**, `pLOF_pDM` **33%**. `pLOF` and
the synonymous control are untouched, as they must be.

That is net of double-counting: 326,810 variants are AlphaMissense-only
against REVEL and CADD, but 6,352 already reach
`pDM` through `SpliceAI` or LOFTEE LC. The mask sizes above are what was actually built,
not a projection.

**And our own mask leans on it just as heavily**: 285,798 of our
`pDM` entries — 32% — come from
AlphaMissense and would not survive REVEL ≥ 0.5 alone.

Three things this makes visible that a mask-by-mask table hides:

1. **`SpliceAI` is used by both, at the same threshold, and lands in a different mask.**
   We treat a spliceogenic variant as loss of function; BRaVa treats it as
   protein-altering. Same evidence, different category — 290,651 variants in BRaVa's
   `pDM` arrive this way.
2. **Each pipeline uses a predictor the other ignores entirely** — AlphaMissense on our
   side, CADD and LOFTEE on theirs. That is most of why the `pDM` Jaccard is 0.26.
3. **Only REVEL is common ground**, and even there the thresholds differ enough to
   matter: we admit a band (0.5–0.773) that BRaVa excludes.

> **SAY —** *"The row I would point at is `SpliceAI`. Both pipelines use it, at the same
> threshold of nought-point-two — and it lands in a different mask. We call a
> spliceogenic variant loss of function; BRaVa calls it protein-altering. Two hundred
> and ninety thousand variants reach their `pDM` that way."*

### BACKUP · *"What is BRaVa and why follow it?"*

The rare-variant biobank consortium standard
(`docs/papers/BRaVa annotation recommendations.pdf`). All of Us and UK Biobank annotate
to it, so **if we want to replicate there, annotating as they do is what makes the
results comparable** — otherwise any difference is unattributable.

Neither is validated against the other here, and this arm cannot adjudicate it. **BRaVa's
document is built on VEP 105 and predates AlphaMissense, so its absence is chronology,
not rejection** — and we did not add it, because a BRaVa mask with one extra predictor
is no longer the BRaVa standard, which is the whole reason the arm exists.

### BACKUP · *"What does `pDM` mean exactly?"* — our masks, and BRaVa's too

**"Probably damaging and not truncating."** The SAIGE group file carries one annotation
per variant and gives `pLOF` precedence, so the 11,540 variants that are both enter the
`pLOF` test and are *absent* from the `pDM` one. A consequence of the file format, not a
choice — but it changes how a `pDM` result reads.

---

## 4 · Ancestry and relatedness

**Figure:** `rare_variant/phase_3/figures/variance.png`

> **SAY —** *"Principal components are covariates — they put ancestry in the model.
> The GRM is a random effect — it tells SAIGE who is related to whom. They are different
> corrections, and confusing them cost this project a rebuild."*

> **SAY —** *"This is the first run of this analysis that meets the eighty percent
> variance rule."*

| | PCs | variance reached |
|---|---|---:|
| original run | 5 / 9 / 10 | 64.2% / 60.8% / 58.6% |
| first pass | 5 / 4 / 3 | 64.2% / 66.7% / 56.5% |
| **this rebuild** | **11 / 15 / 16** | **80.3% / 83.3% / 84.1%** |

### BACKUP · *"Why the release's PCA and not your own?"*

The first pass re-ran a PCA to close a coverage gap in the original pipeline. **That gap
did not exist**, and it was checkable three ways:

- the original computed **no PCA at all** — its PCs are identical to the release's at
  `max|difference| = 0.00e+00`, across all 24 components in all three cohorts
- there is no `--pca` in any of its scripts and no eigenvector file in its output
- the release's by-ancestry exome PCA covers **100%** of the analysable cohort

Its `step7_ldprune.bsub` builds the **GRM**. A GRM step was read as a PCA step. That
recomputation was the only real methodological divergence from the original run, and
removing it is what this rebuild exists for.

### BACKUP · *"Does '80% of the variance' mean 80% of everything?"*

No, and this should be said rather than hidden. It is 80% of what the **top twenty**
eigenvalues capture, because plink publishes twenty. Twenty components come nowhere near
80% of total genotypic variance. The rule holds — it is a proportion of a stated
denominator.

### BACKUP · *"Was the GRM gap real?"*

Yes, and it is the one thing we did rebuild. The original's pruned genotypes were built
over a keep list already cut: **196 EUR and 34 AFR** cohort members were absent. SAIGE
intersects its phenotype file with the GRM, so those people would have been dropped
**silently** — no warning, no log line. Marker counts reproduce to within 7 and 2, which
is what confirms the parameters are the original's. **0 of the tested cohort is outside
the GRM in any of the nine cells.**

### BACKUP · *"Anything you knowingly left broken?"*

One, deliberately. The combined GRM holds **38,833 markers for 70,925 people** against
EUR's 53,920 for 51,867 — thinner than a subset of itself. The cause is `--hwe 1e-6`
applied **across ancestries**, which removes population structure rather than bad
genotypes. Left alone because fixing it would be a third difference from the original
run and would change the null model of every combined analysis; a thin GRM errs
**conservative**, and no combined analysis has come close to a bar. **If a combined
result ever approaches significance, this is the first thing to redo.**

---

## 5 · Results

**Figure:** `rare_variant/phase_5/figures/manhattan.png` — **our annotation**, three
phenotypes × three cohorts

> **SAY —** *"Rare-variant burden, nine cells. Each point is a gene, not a variant — so
> there are no peaks to look for. One high point alone is all a real signal would
> produce here. Nothing reaches the line."*

| phenotype | cohort | genes | min omnibus p | best gene | short by | min q |
|---|---|---:|---:|---|---:|---:|
| broad | combined | 17,943 | 2.88e-05 | `BPTF` | 10.3× | 0.198 |
| broad | EUR | 17,928 | 3.31e-05 | `GYS2` | 11.9× | 0.477 |
| broad | AFR | 17,789 | 1.40e-05 | `CFH` | 5.0× | 0.248 |
| bilateral | combined | 17,941 | 2.06e-05 | `PCBD1` | 7.4× | 0.239 |
| **bilateral** | **EUR** | 17,921 | **6.33e-06** | **`FBXO25`** | **2.3×** | **0.113** |
| bilateral | AFR | 17,778 | 1.46e-05 | `IGSF9` | 5.2× | 0.259 |
| tinnitus | combined | 17,940 | 1.91e-05 | `CTNNA3` | 6.9× | 0.343 |
| tinnitus | EUR | 17,923 | 6.75e-05 | `FXYD3` | 24.2× | 0.712 |
| tinnitus | AFR | 17,777 | 4.11e-05 | `POLD1` | 14.6× | 0.496 |

Bar: `0.05 / genes` ≈ 2.79e-06, plus FDR q < 0.10. **Zero hits under either.**

### The same three broad cells under the other two annotations

**Figure:** `pmbb_hl_brava/phase_5/figures/manhattan_annotations.png` — **broad only**,
three annotations × three cohorts

> **SAY —** *"Here is the same picture with the other axis held fixed. One phenotype,
> three cohorts across, and the three annotations down the rows. Read down a column:
> the people, the covariates, the GRM and the null model are identical, and only the
> mask changes. Nothing reaches its bar in any of the nine."*

**The table above is our own mask.** The **figure** is broad only, so it has three cells
per annotation rather than nine. The BRaVa arms themselves now cover all three
phenotypes — bilateral and tinnitus were re-annotated and run on 2026-10-29, and they
are tabulated two subsections below.

> ℹ A panel may show two or three genes fewer than the table says were tested. Those
> are genes with no entry in the position map — `SUMO2`, `DEFB130A`, `TRIM49D2` — which
> cannot be placed on a chromosome axis. None is anywhere near a bar, and the figure
> refuses to render if one that is ever gets dropped.

| cohort | | genes | min omnibus p | best gene | short by | min q |
|---|---|---:|---:|---|---:|---:|
| combined | ours | 17,943 | 2.88e-05 | `BPTF` | 10.3× | 0.198 |
| combined | BRaVa | 16,742 | 2.33e-05 | `PSG8` | 7.8× | 0.390 |
| combined | **BRaVa + AM** | 16,766 | **4.35e-05** | **`PSG8`** | **14.6×** | 0.390 |
| EUR | ours | 17,928 | 3.31e-05 | `GYS2` | 11.9× | 0.477 |
| EUR | BRaVa | 16,697 | 1.77e-04 | `PSG8` | 59.0× | 0.914 |
| EUR | **BRaVa + AM** | 16,740 | **2.14e-04** | **`PSG8`** | **71.7×** | 0.964 |
| AFR | ours | 17,789 | 1.40e-05 | `CFH` | 5.0× | 0.248 |
| AFR | BRaVa | 16,414 | 2.16e-05 | `RNF149` | 7.1× | 0.202 |
| AFR | **BRaVa + AM** | 16,583 | **2.79e-05** | **`ACLY`** | **9.3×** | 0.463 |

Each arm's bar is `0.05 / genes it tested` — 2.79e-06 ours,
2.99e-06 BRaVa, 2.98e-06 BRaVa + AM in combined.
**Zero hits in any annotation, in any cohort.**

> **SAY —** *"And look at the best gene — it is labelled on every panel. Ours are
> `BPTF`, `GYS2` and `CFH`. BRaVa's are `PSG8`, `PSG8` and `RNF149`. Add AlphaMissense
> and AFR changes again, to `ACLY`. Not one of ours survives a change of annotation,
> which is the same thing section six says about the ClinGen genes — visible here in
> the headline row, where it is harder to argue with."*

> ⚠ **Note to self.** None of these six is a ClinGen gene and none is significant. The
> top gene of a null ranking is the luckiest gene, not a candidate — do not let the
> name get written down.

**EUR is the one cell that moves a lot**, 11.9× to 59.0×. BRaVa's masks are smaller, so
each gene carries fewer alleles and the arm has less to test. That is expected and is
not a verdict on either annotation.

### The other two phenotypes, same three annotations

Run 2026-10-29 so that this page is not three phenotypes wide on our mask and one
phenotype wide on BRaVa's. There is no figure for these — only the tables below and the
backup page `findings_brava_other_phenotypes.md`.

**Bilateral HL**

| cohort | | genes | min omnibus p | best gene | short by | min q |
|---|---|---:|---:|---|---:|---:|
| combined | ours | 17,941 | 2.06e-05 | `PCBD1` | 7.4× | 0.239 |
| combined | BRaVa | 16,736 | 5.15e-05 | `MCC` | 17.2× | 0.861 |
| combined | **BRaVa + AM** | 16,763 | **5.15e-05** | **`MCC`** | **17.3×** | 0.751 |
| EUR | ours | 17,921 | 6.33e-06 | `FBXO25` | 2.3× | 0.113 |
| EUR | BRaVa | 16,688 | 9.66e-05 | `SIPA1L2` | 32.2× | 0.619 |
| EUR | **BRaVa + AM** | 16,733 | **6.99e-05** | **`CSE1L`** | **23.4×** | 0.716 |
| AFR | ours | 17,778 | 1.46e-05 | `IGSF9` | 5.2× | 0.259 |
| AFR | BRaVa | 16,388 | 5.85e-05 | `ACD` | 19.2× | 0.742 |
| AFR | **BRaVa + AM** | 16,566 | **3.93e-05** | **`ACD`** | **13.0×** | 0.652 |

**Tinnitus**

| cohort | | genes | min omnibus p | best gene | short by | min q |
|---|---|---:|---:|---|---:|---:|
| combined | ours | 17,940 | 1.91e-05 | `CTNNA3` | 6.9× | 0.343 |
| combined | BRaVa | 16,738 | 2.91e-05 | `DBH` | 9.7× | 0.277 |
| combined | **BRaVa + AM** | 16,763 | **3.72e-05** | **`CELF6`** | **12.5×** | 0.505 |
| EUR | ours | 17,923 | 6.75e-05 | `FXYD3` | 24.2× | 0.712 |
| EUR | BRaVa | 16,691 | 8.61e-05 | `TNFRSF10C` | 28.8× | 0.737 |
| EUR | **BRaVa + AM** | 16,736 | **8.92e-05** | **`TNFRSF10C`** | **29.8×** | 0.648 |
| AFR | ours | 17,777 | 4.11e-05 | `POLD1` | 14.6× | 0.496 |
| AFR | BRaVa | 16,387 | 5.88e-05 | `TRMT13` | 19.3× | 0.634 |
| AFR | **BRaVa + AM** | 16,562 | **1.20e-04** | **`KCNJ4`** | **39.7×** | 0.829 |

Each arm's bar is `0.05 / genes it tested`, as above — in combined, 2.79e-06 ours,
2.99e-06 BRaVa, 2.98e-06 BRaVa + AM.
**Zero hits in either phenotype, in any annotation, in any cohort.** With the broad table
above, that is **27 rare-variant arms and no hit in any of them.**

> **SAY —** *"We ran bilateral and tinnitus under both BRaVa masks too. Same answer, and
> it was the same answer before we changed the mask. The one thing worth pointing at is
> the bilateral EUR row: `FBXO25` at two-point-three is the closest of all twenty-seven
> arms we ran, and it is under OUR annotation. Re-annotating to BRaVa pushes that cohort
> out to thirty-two-fold and twenty-three-fold short. BRaVa does not rescue `FBXO25` and
> does not produce anything to replace it."*

**No gene is top under all three annotations in any of these six cells.** Three cells
have a gene holding across two — `MCC`, `ACD`, `TNFRSF10C` — and every time it is the
two BRaVa masks agreeing with each other, which differ by a single rule. That is the
same instability the broad row shows, and the same reason §6 gives for not writing down
the name of a top gene in a null ranking.

> ℹ The ClinGen enrichment does **not** appear on either phenotype under any annotation:
> four of the eighteen arms put a single listed gene in a top 50 against 0.26 expected,
> *p* ≈ 0.24, and the other fourteen put none. The enrichment is specific to broad, under
> all three annotations — which is the opposite of what an annotation artefact would look
> like. Numbers on the backup page.

**Figure:** `exwas/phase_5/figures/manhattan.png`

> **SAY —** *"Common-variant ExWAS, same nine cells. Here each point is a variant. Best
> is bilateral AFR at 7.7e-07 — fifteen-fold short of the five-times-ten-to-the-minus-
> eight convention."*

**Figure:** `synthesis/figures/how_close.png`

> **SAY —** *"This is the one figure to look at. Twenty-seven cells — our eighteen, the
> original run's six, and the BRaVa annotation's three — and the x-axis is how far each
> one fell short of its own bar. Everything is to the right of the line."*

> **SAY —** *"The closest cell on the whole figure is the original run's burden in
> combined, at one-point-nine. Ours is two-point-three. Neither reaches, and the gap
> between them is not a verdict on either pipeline — their gene set is bigger, which
> buys both a looser bar and more chances at a small p."*

> **SAY —** *"And the second reading is the useful one: the rare-variant arms land an
> order of magnitude closer than the common-variant ones, in every single run. That is
> the statistical version of the preference this group already held on biological
> grounds."*

### BACKUP · *"`FBXO25` is close — what is it?"*

Nothing yet, and the honest answer is thin. Its entire signal is `pLOF` in the ultra-rare
band: **16 variants, 18 alleles, 7 in cases against 11 in controls** among 2,547 cases
and 37,596 controls. SAIGE's `beta` implies OR 41; a Fisher test on the same counts gives
9.4 — that gap is what an effect estimated on seven alleles looks like. `pDM` alone is
null (p = 0.83) and adding it only dilutes.

There is also an open methodological question about `FBXO25` specifically — see §9.

### BACKUP · *"Why two different bars?"*

They answer different questions and the split is principled. `5e-8` is the genome-wide
convention and counts nothing we did. FDR is a threshold over a count of tests we
actually performed, which is why it applies to the burden arm and not to the ExWAS.

**The ExWAS carries two bars and they read very differently**, so have both:

| | bar | our best is short by |
|---|---:|---:|
| genome-wide convention | `5e-8` | **15×** |
| secondary Bonferroni, `0.05 / 118,049 variants` | 4.24e-07 | 1.8× |

The convention is the stricter and is the one reported. Quote 15×, not 1.8×.

---

## 6 · The one positive result

**Figure:** `rare_variant/phase_5/figures/clingen.png`

> **SAY —** *"Known deafness genes cluster at the top of the broad combined ranking far
> more than chance allows. Five ClinGen Definitive-or-Strong genes in the top fifty,
> against point-two-six expected. p equals five-point-nine times ten to the minus six."*

| arm | ClinGen in top 50 | expected | p |
|---|---:|---:|---:|
| **broad combined** | **5** | 0.26 | **5.91e-06** |
| broad EUR | 2 | 0.26 | 2.78e-02 |
| broad AFR | 0 | 0.26 | 1.00 |
| bilateral, all three | 0 | 0.26 | 1.00 |
| tinnitus, all three | 0 | 0.26 | 1.00 |

The five are `SIX1`, `GJB3`, `COCH`, `TMPRSS3`, `MYO6`.

> **SAY —** *"The obvious objection is that these genes are simply better covered — they
> are, more than twice over. So we tested it directly, and it failed: two thousand draws
> of ninety-three genes matched on coverage never once reached five. The result is
> stronger after that test than before it."*

> **SAY —** *"And none of the five is significant on its own. Not one. This is a
> statement about the ranking, and no gene here can be named as a finding."*

**Figure:** `pmbb_hl_brava/phase_5/figures/clingen_brava.png`
**Figure:** `synthesis/figures/annotation_comparison.png`

> **SAY —** *"Then we did something harder. We re-ran the whole broad analysis under the
> BRaVa annotation — a mask set that disagrees with ours about four fifths of the
> variants in `pDM`. Everything else held fixed: same people, same covariates, same GRM,
> the same fitted null models. Only the mask differs."*

> **SAY —** *"The headline does not move. Combined, we were ten-fold short of the bar and
> BRaVa is seven-point-eight. AFR, five and seven. EUR is the one that moves — twelve to
> fifty-nine — because BRaVa's masks are smaller, so each gene carries fewer alleles and
> there is less to test. Nothing reaches, under either."*

> **SAY —** *"The enrichment survives. Five genes in the top fifty under both, p of
> five-point-nine times ten to the minus six ours, seven-point-eight BRaVa's.
> Essentially unchanged."*

| cohort | ours | BRaVa | **BRaVa + AM** |
|---|---:|---:|---:|
| combined | 5 (5.91e-06) | 5 (7.83e-06) | **3 (2.60e-03)** |
| EUR | 2 (2.78e-02) | 2 (3.04e-02) | **3 (2.61e-03)** |
| AFR | 0 (1.00e+00) | 1 (2.45e-01) | **1 (2.43e-01)** |

ClinGen Definitive/Strong genes in the top 50, 0.26–0.28 expected throughout.

> **SAY —** *"And the third column is the one-variable experiment. BRaVa and BRaVa-plus-
> AlphaMissense differ by exactly one rule, so any difference between them is down to
> AlphaMissense and nothing else. It is the only controlled comparison we have — ours
> against BRaVa differs in four things at once."*

> **SAY —** *"What it shows is a trade, not an improvement. Combined drops from five
> genes to three. EUR rises from two to three. The enrichment holds in every column, but
> adding a predictor did not make it stronger."*

**Why adding variants can weaken a burden signal.** AlphaMissense brings 320,417
variants into `pDM` — a 44% increase. A burden test asks whether a gene's rare alleles
are enriched in cases; adding alleles that are not enriched **dilutes** that. Where the
ClinGen signal sat in a small, well-chosen variant set, a bigger set buries it. Where
coverage was the limiting factor, it helps. Combined and EUR are those two cases.

**The declared test is the pure BRaVa combined cell** — fixed in
`pmbb_hl_brava/PREMISES.md` P5 before anything ran, computed at p = 7.83e-06, and
closed. **A test cannot be re-declared onto a different mask after the fact**, so the
BRaVa + AM column is a secondary result throughout, generated after the first was
answered.

**Three things have now failed to move this result** — changing the PCA source, raising
the PC counts, and adding deduplication before the combination. **Pure BRaVa is the
fourth.** BRaVa + AlphaMissense is the first thing that did move it, and it moved the
count rather than the conclusion: still enriched, at p = 2.60e-03 instead of 7.83e-06.

> **SAY —** *"And the BRaVa figure carries its own control in the bottom row. Same test,
> same cohorts, run on synonymous variants — which carry no predicted consequence and
> must not rank deafness genes. The top row has five in the top fifty; the bottom row
> has none, and the first ClinGen gene does not turn up until past rank six hundred."*

> **SAY —** *"And here is the part I would draw your attention to. Which genes get
> there is not stable at all."*

Rank in the top 50, by annotation. **Seven genes reach one somewhere; two reach all
three.**

| gene | ours | BRaVa | BRaVa + AM | |
|---|---:|---:|---:|---|
| `COCH` | 23 | 4 | **2** | in all three |
| `SIX1` | 4 | 13 | **26** | in all three |
| `GJB3` | 16 | 43 | — | |
| `RIPOR2` | — | 32 | **33** | |
| `TMPRSS3` | 30 | — | — | ours only |
| `MYO6` | 35 | — | — | ours only |
| `CEACAM16` | — | 39 | — | BRaVa only |

> **SAY —** *"Only `COCH` and `SIX1` are there under all three annotations. Three of the
> seven appear under exactly one. And across the ninety-two ClinGen genes ranked by
> both, the median one moves nearly four thousand places out of seventeen thousand —
> only four stay within a hundred."*

> **SAY —** *"So the ranking reproduces and the names do not. That is the strongest
> statement this result supports: the pipeline is detecting that known deafness genes,
> as a class, carry more case-weighted rare variation than chance allows. It is not
> detecting any particular gene — and anyone who took `COCH` and `MYO6` from the first
> version took two genes, one of which does not reproduce under either of the others."*

### BACKUP · *"Why did `MYO6` fall so far?"*

Because the counts are tiny, and this is the clearest illustration of it in the project.

Both annotations drive `MYO6` from the **same cell** — `pLOF` at MAF 0.0001. Ours counts
**11 case alleles against 28 controls**; BRaVa's counts **8 against 23**. LOFTEE declines
to call three of ours high-confidence.

**Three alleles, and p moves from 6.5e-04 to 6.9e-03** — an order of magnitude.

`TMPRSS3` falls for a different reason: our signal lives in a broad `pDM` cell with 90
case alleles that BRaVa's REVEL and CADD gates exclude. `CEACAM16` rises for the mirror
reason — CADD ≥ 28.1 admits 141 case alleles where we see 4.

Gene by gene, all 100: `pmbb_hl_brava/phase_5/results/GENE_MOVEMENT.md`.

### BACKUP · *"Did anything act as a negative control?"*

Two things, and the second is new.

**Tinnitus** finds zero, and ClinGen's panel is a *deafness* list, so it should.

**The synonymous mask** is the real control. BRaVa category 4 — synonymous variants with
`SpliceAI < 0.2`, 16,781 genes, 1.59M variants — carries no predicted functional
consequence, so it must not rank deafness genes. It does not: zero at the declared depth
and tier in all three cohorts, and roughly the chance-expected count elsewhere
(1 against 0.65 at depth 100 in EUR, p = 0.48).

The bottom row of `clingen_brava.png` is that result. **That matters because it rules
out a structural** artefact — batch, coverage or
relatedness leaking through the null model — which would have produced an
identical-looking enrichment and meant nothing. **No other check in this project would
have caught it.** It was run in the same job array as the burden grid so it could not be
forgotten and quietly assumed to have passed.

### BACKUP · *"How exactly did you test the coverage objection?"*

ClinGen genes have median MAC **453 against 190** (Mann-Whitney p = 1.1e-11), so the
objection is real and had to be answered rather than argued with.

2,000 draws of 93 non-ClinGen genes, matched on log₁₀ MAC within a window of 0.10:

| | |
|---|---|
| observed | **5** ClinGen genes in the top 50 |
| matched draws | mean 0.20, **max 3**, never reached 5 |
| empirical p | **< 0.0005** |

A weaker check points the same way: across MAC sextiles the fraction of p below 0.05 is
flat at ~0.05, and the *median* p **rises** with coverage — the opposite of the bias in
question.

### BACKUP · *"Did the rebuild change this result?"*

No — **identical to the first pass, to the digit, with the same five genes**, after
changing the PCA source, raising PC counts from 5/4/3 to 11/15/16, and adding
deduplication before the combination. At the looser Definitive+Strong+Moderate tier it is
stronger still: 6 of the top 50 against 0.31 expected, p = 6.57e-07.

The annotation change is the one that *did* move something — not the enrichment, but
which genes carry it. See the gene-swap table above.

### BACKUP · *"Tinnitus found zero — is that a failure?"*

The opposite; it is the closest thing to a negative control we have. ClinGen's panel
lists **deafness** genes, not tinnitus genes, so it should not enrich there. Since 66% of
tinnitus cases are shared with the broad arm, an artefact of the *pipeline* would have
carried across. It did not. Weak on its own — that arm would likely miss a real
enrichment too — but it points the right way.

---

## 7 · Why nothing is significant

**Figure:** `rare_variant/phase_5/figures/power.png`

> **SAY —** *"There is almost nothing to test. The median gene carries forty-nine rare
> alleles across fifty-seven thousand people — five of them in cases. Sixty-four percent
> of genes carry fewer than ten. A burden test on five case carriers cannot detect
> anything, whatever the true effect is."*

Cohort needed for 80% power at `0.05/genes`:

| | OR 1.5 | OR 3 | OR 5 |
|---|---:|---:|---:|
| median gene | 2.1M | 287k | 134k |
| 90th percentile gene | 277k | 38k | 18k |

**This cohort is 57,498. For the median gene it is not powered even at OR 5.**

**Figure:** `exwas/phase_6/figures/power.png`

> **SAY —** *"The common-variant side has the opposite problem — coverage is fine,
> effect size is the limit. Common-variant effects on age-related traits sit around odds
> ratio one-point-one. To see that at the median frequency we would need four hundred
> and forty-four thousand people."*

> **SAY —** *"So the honest headline is not 'there is no association'. It is 'no effect
> larger than this cohort could see' — and this cohort can see very little."*

### BACKUP · *"What is the sharpest thing you can actually claim?"*

In the four well-covered ClinGen genes — `GJB3`, `COCH`, `MYO6`, `TMPRSS3` — this study
**would have detected OR ≥ 1.7 and did not**. So if their effect exists in this
population it is smaller than that: real but modest, consistent with polygenic risk in
adult-onset hearing loss rather than the Mendelian effects that put them on the panel.

`SIX1` is the exception worth naming: MAC 87, detectable only from OR 6.31, and still the
**4th gene** in the whole ranking.

### BACKUP · *"Would All of Us or UK Biobank solve it?"*

For the rare-variant arm, substantially: ~250k people resolves OR 1.3 in those four
genes. Three caveats, and say all three —

1. `SIX1` is **not** rescued at that scale; 87 alleles would need 1.2M.
2. The power model is optimistic: it assumes every masked variant is causal.
3. **Phenotype comparability in those biobanks has not been checked.** That is the one
   thing that could invalidate the plan.

And a fourth if tinnitus comes up: prevalence enters power directly, so a cohort sized
for broad hearing loss is **half** what tinnitus needs.

---

## 8 · The hypothesis we started from

> **SAY —** *"This project exists because of `ZNF175` — Park 2021 in Nature Medicine
> reported it associated with tinnitus in an earlier PMBB release. No arm of this project
> had ever tested tinnitus. We added one, and we pre-registered the gene as the declared
> target before running it, so the result would be reported whatever it said."*

> **SAY —** *"It reaches nothing. And this one is not a coverage failure — the gene
> carries five hundred and eighty-seven rare alleles against a median of a hundred and
> seventy-eight. So the statement is sharper than 'underpowered': an effect of odds ratio
> two-point-eight or larger had an eighty percent chance of being seen, and was not."*

| | best of all 18 cells | bar |
|---|---:|---:|
| burden omnibus | p = 0.324 (tinnitus EUR) | 2.79e-06 |
| ExWAS | p = 0.014 (**bilateral** AFR) | 5e-8 |

> ⚠ **Note to self, not a line to read.** Say *"does not hold at this cohort size"*,
> never *"is wrong"*. Smaller effects are completely untouched by this result, and Park
> 2021 was a different release and a different pipeline.

### BACKUP · *"Was the direction a surprise?"*

No, and it was recorded in advance so it could not later be presented as a discovery. The
original run's own delivered tables put `ZNF175` **better on hearing loss** (p = 0.040
combined, 0.022 EUR) than on tinnitus (0.331 / 0.139 / 0.064) — the wrong way round for
the hypothesis. Our corrected run does not reproduce that ordering either way; both are
far too distant from any bar for the comparison to carry weight.

Full detail, all 18 cells: `ZNF175.md`.

---

## 9 · One open methodological question

> **SAY —** *"One thing I want a decision on rather than a nod."*

Each gene's nine cells are combined with ACAT. Two kinds of cell can be identical, and we
handle only one:

| | status |
|---|---|
| **same MAF cutoff, different mask** — a gene with no `pDM` variants makes `pLOF` and `pLOF;pDM` the same test | **removed before combining** (raised by Nikki, 2026-10-14) |
| **same mask, looser cutoff** — a gene with no variants between two ceilings makes those cells the same test | **not removed** |

`FBXO25` is the clean case: 16 `pLOF` variants, all ultra-rare, so its three `pLOF` cells
are **one test counted three times** and its best p enters with weight 3/9 instead of 1/5.
**56–68% of cells have at least one twin.**

Neither treatment is invalid — ACAT admits arbitrary weights. But the implicit weighting
is *"how many cutoffs did this test survive"*, which was never a stated choice and favours
genes whose signal is ultra-rare.

> **SAY —** *"No arm crosses any bar either way, so no conclusion turns on it. One
> sentence does: `FBXO25` is thirteen percent short of the FDR bar as we report it, and
> eighty-eight percent short if each distinct test counts once. Since it is our nearest
> miss, that sentence gets quoted — so I would like the choice made rather than
> inherited."*

| arm | min q, as reported | min q, distinct tests |
|---|---:|---:|
| broad combined | 0.198 | 0.198 |
| broad EUR | 0.477 | 0.446 |
| broad AFR | 0.248 | 0.248 |
| bilateral combined | 0.239 | 0.247 |
| **bilateral EUR** | **0.113** | **0.188** |
| bilateral AFR | 0.259 | 0.344 |
| tinnitus combined | 0.343 | 0.411 |
| tinnitus EUR | 0.712 | 0.801 |
| tinnitus AFR | 0.496 | 0.608 |

Both are already carried in `rare_variant/phase_4/results/step2/all_cells.tsv`, per cell
and per gene, so the decision can be made on the numbers.

---

## 10 · What I need next

> **SAY —** *"Three things, in order of how much they matter. The first one is the
> one I would act on now."*

| | |
|---|---|
| **1. Re-run the cohort on AudBase audiograms instead of PMBB phecodes** | access in progress. A phecode records who got **coded**; an audiogram records who was **measured**. This is a better phenotype, not another method — and the distinction matters, because another statistical approach on the same labels will not change anything. |
| **2. Confirm phenotype comparability in All of Us / UK Biobank** | the single thing that could invalidate the replication plan. The **annotation** half of that question is now settled — we have a BRaVa-annotated arm, so a BRaVa-annotated replication is testing the same claim we are |
| **3. A decision on §9** | and on whether the poster correction (backup B1) goes anywhere |

### Why the audiogram arm is the strongest thing on this list

It works on a **different lever** from everything in §7. The power argument there is
about cohort size; this one is about **misclassification**, and it can be acted on
without a new biobank, a new consent or a new data agreement.

Two gains, and the second is probably the larger:

| | |
|---|---|
| **cases we never had** | people with measured hearing loss who were never coded for it |
| **controls we should never have had** | our 50,755 controls are "no ear evidence in the record" — not "measured and normal". Age-related hearing loss is common and under-coded, so some unknown share of them are undiagnosed cases. **A case sitting in the control group pushes the test toward the null**, so this is cost we are paying now and cannot currently measure. |

**Expected, not promised.** We cannot size either gain until we see the data. The first
thing to measure on arrival is how many current *controls* have an abnormal audiogram —
that number alone says whether the phenotype was the binding constraint.

---

## BACKUP · B1 — the poster, only if raised

The summer poster reports six genome-wide significant results — `KNL1` and `ZFPM1`,
three unique variants across two cohorts.

| variant | in the v4 release? | measured call rate | poster's own filter |
|---|---|---:|---|
| `chr15:40611486:A:G` | yes | **0.2013** | < 0.99 → should have been removed |
| `chr16:88533289:A:C` | yes | **0.9617** | < 0.99 → should have been removed |
| `chr16:88533290:G:C` | yes | **0.9473** | < 0.99 → should have been removed |

> *"variants with a genotype call rate < 0.99 and a Minor Allele Frequency (MAF) < 0.01
> were removed"* — the poster's own methods

All three are **absent from the pipeline's own QC output**: they exist in the release and
do not survive `variant_qc`, the stage named for call rate. They were never in the data
step 2 reads.

**We reproduce the delivered ExWAS files at Pearson r = 0.979–0.990** on −log₁₀p across
70k–118k shared variants. The poster disagrees with its own pipeline's output, not with
us.

**Framing:** this is "three variants did not clear a filter the poster says was applied",
not "the poster is wrong about the biology". The finding belongs to the pipeline, not to
a person — Elena is an undergraduate on a summer programme. Have the numbers; do not
volunteer the slide.

---

## BACKUP · B2 — *"what about `CX3CR1`?"*

Asked on 2026-10-30. `CX3CR1` is the fractalkine receptor and appears in the cochlear
macrophage / age-related hearing loss literature, so it is a reasonable thing to ask
about. **It is tested in all 36 arms and it is not a result.**

### Where it lands in the declared arm — broad combined

| annotation | rank | omnibus *p* |
|---|---:|---:|
| ours | 3,233 / 17,943 | 0.211 |
| BRaVa | 3,629 / 16,742 | 0.249 |
| BRaVa + AM | 11,848 / 16,766 | 0.794 |
| **synonymous — the control** | **1,941 / 16,776** | **0.119** |

**The control ranks it higher than any of the three real masks do.** That is the whole
answer, and it is worth giving in that form. In broad AFR it is starker: our mask puts
`CX3CR1` at rank 9,152 (*p* = 0.55), the synonymous mask at rank **951** (*p* = 0.051).
A gene that the no-consequence control likes better than the real masks is a gene the
data has no opinion about.

### Its best cell anywhere, and why it is not evidence

Best across all 27 burden arms: **bilateral EUR, our annotation, rank 83 of 17,921,
*p* = 4.57e-03, q = 0.939.** That is **1,639× short** of its Bonferroni bar.

It comes from one cell — `pLOF`, max MAF 1e-04:

| | alleles | AF |
|---|---:|---:|
| cases | **4** / 5,094 | 7.9e-04 |
| controls | 7 / 75,192 | 9.3e-05 |

An 8.4-fold ratio **built on four case alleles.** One carrier either way moves that *p*
by an order of magnitude. And in the same cohort the gene's `pDM` cells run the other
way entirely — **0 case alleles in all three of them**, against 17 to 26 in controls.
§7's power argument applies to this gene exactly as it does to `FBXO25`.

### The annotation detail worth knowing

**`CX3CR1` has no `pLOF` variants at all under BRaVa.**

| | pLOF | pDM |
|---|---:|---:|
| ours | **10** | 21 |
| BRaVa | **0** | 10 |
| BRaVa + AM | **0** | 25 |

LOFTEE high-confidence calls none of the ten our term matching calls. So the gene has
nine cells under our mask and only three under BRaVa's — with no `pLOF`, the `pLOF;pDM`
group is identical to `pDM` and the merge collapses it. **The one cell that produces
`CX3CR1`'s best *p* does not exist outside our own annotation.**

### Common variants

Two variants in the gene's window clear ExWAS QC. The better is `rs3732379`, the
classic **V249I** missense (AlphaMissense `likely_benign`):

| | tinnitus EUR |
|---|---|
| *p* | 0.024 — **479,000× short** of 5e-08 |
| AF cases / controls | 0.298 / 0.282 |
| BETA | +0.080 |

A 1.6-percentage-point frequency difference on a variant carried by more than a quarter
of the cohort.

### Framing

> **SAY, if asked —** *"We tested it. In the declared analysis it sits at rank three
> thousand of eighteen thousand, and the synonymous control ranks it higher than the
> real mask does. Its best number anywhere rests on four case alleles and comes from a
> mask category that disappears when we annotate to the BRaVa standard. If `CX3CR1` is
> real in hearing loss, this cohort cannot see it."*

`CX3CR1` is **not** on the ClinGen Definitive/Strong list, so it never entered the
enrichment test in §6 — it is neither a hit nor a miss there.

Numbers: `rare_variant/phase_4/results/{omnibus,cells}_<pheno>_<cohort>.tsv`,
`pmbb_hl_brava/phase_4/results/` for the BRaVa arms, and
`exwas/phase_4/results/merged_<pheno>_<cohort>.tsv` for the two common variants.

---

## Things not to say

| don't | do |
|---|---|
| "we found nothing" | "nothing reaches the threshold, and we measured how far away it is" |
| "we found `COCH` / `MYO6`" | "known deafness genes cluster at the top of the ranking — and under a different annotation three of the five change, so the names are not the finding" |
| "the bilateral restriction destroyed the signal" | "at 3,164 cases the restriction cannot answer the question either way" |
| "our pipeline is better than the original" | "no run reaches its threshold; the comparison is not a ranking" |
| "there is no association with hearing loss" | "no effect larger than this cohort could see" |
| "`ZNF175` was wrong" / "Park was wrong" | "it does not hold at this cohort size; in the combined arm we would have seen OR ≥ 2.8 and did not" |
| "tinnitus found nothing either, same story" | "it is the rarest phenotype — at 5.3% cases it needs twice the cohort" |
| "BRaVa's annotation is better" / "ours is better" | "neither is validated against the other here; the arm exists for comparability and as a stress test, and it cannot adjudicate that" |
| "the enrichment is weaker under BRaVa" | "the p is essentially the same; what changed is which genes carry it" |

---

## Figures to attach, in order of use

| § | file |
|---|---|
| 2 | `synthesis/figures/pipeline.png` |
| 4 | `rare_variant/phase_3/figures/variance.png` |
| 5 | `rare_variant/phase_5/figures/manhattan.png` — our annotation, 9 cells |
| 5 | `pmbb_hl_brava/phase_5/figures/manhattan_annotations.png` — three annotations, broad |
| 5 | `exwas/phase_5/figures/manhattan.png` |
| 5 | `synthesis/figures/how_close.png` |
| 6 | `rare_variant/phase_5/figures/clingen.png` — our annotation, 9 cells |
| 6 | `pmbb_hl_brava/phase_5/figures/clingen_brava.png` — BRaVa, with the synonymous control |
| 6 | `synthesis/figures/annotation_comparison.png` |
| 7 | `rare_variant/phase_5/figures/power.png` |
| 7 | `exwas/phase_6/figures/power.png` |

Held in reserve, not attached unless asked:
`rare_variant/phase_3/figures/what_pcs_see.png` (what a PC is measuring),
`rare_variant/phase_5/figures/vs_first_pass.png` (did the rebuild move anything —
ρ = 0.93–0.97), `exwas/phase_5/figures/lambda_mhc.png` (is the MHC under control).

## Where the numbers come from

All paths relative to `analysis/pmbb_hl/`.

| | |
|---|---|
| cohorts | `rare_variant/phase_1/results/01_cohorts.json` |
| masks | `rare_variant/phase_2/results/02_masks_manifest.json` |
| PCs, GRM | `rare_variant/phase_3/results/01_covariates.json` |
| burden, per gene | `rare_variant/phase_4/results/omnibus_<pheno>_<cohort>.tsv` |
| burden, every cell | `rare_variant/phase_4/results/step2/all_cells.tsv` — 1.4M rows |
| ExWAS, per variant | `exwas/phase_4/results/merged_<pheno>_<cohort>.tsv` |
| ClinGen enrichment | `rare_variant/phase_5/results/02_enrichment.json` |
| power, matched test | `rare_variant/phase_6/results/` |
| the full written version | `synthesis/CONSOLIDATED.md` |
| `ZNF175` | `ZNF175.md` · pre-registration in `PREMISES_tinnitus.md` |

The BRaVa arm lives one level up, in `analysis/pmbb_hl_brava/`:

| | |
|---|---|
| what it is and why | `README.md` · pre-registration in `PREMISES.md` |
| how far the two annotations are apart | `phase_2/results/03_mask_comparison.json` |
| the declared test and the control | `phase_5/results/FINDINGS.md` |
| why each gene moved | `phase_5/results/GENE_MOVEMENT.md` · `02_gene_movement.tsv` |

Each phase also writes a `FINDINGS.md` beside its results.
