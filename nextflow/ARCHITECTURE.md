# Architecture — draft v1 (2026-11-10)

Status: **design only, nothing built.** This file is the thing to argue with before any
`.nf` is written.

## Scope, fixed

| | decision |
|---|---|
| biobank | **PMBB at Penn only**, run on the LPC (LSF + apptainer). No other biobank is designed for. |
| ancestries | **fixed: `combined`, `EUR`, `AFR`.** A unit may run a subset (e.g. `bc_crep` runs `combined` only), never a label outside these three. |
| mask schemes | **fixed: `custom`, `brava`, `brava_am`** — the three this project already runs (section 2, B3). |

Changes since v0: dropped the generic-biobank and nf-core goals; ancestries and mask
schemes are no longer open questions.

Goal: one Nextflow pipeline that takes *any* phenotype defined over biobank EHR codes and
runs the two association arms this project already runs by hand:

- **ExWAS** — single-variant SAIGE, MAF floor (today: `analysis/pmbb_hl/exwas/`)
- **Rare-variant burden** — SAIGE group tests over annotation masks, Cauchy/ACAT per gene
  (today: `analysis/pmbb_hl/rare_variant/`, `pmbb_hl_brava/`, `pmbb_hl_brava_posctl/`)

Acceptance: the pipeline reproduces the existing hand-run results — HL broad / bilateral /
tinnitus (`pmbb_hl`) and the BRCA2 positive control (`pmbb_hl_brava_posctl`) — before it
is used for anything new.

---

## 1. Design principles

1. **Phenotypes are data, not code.** Adding breast cancer, tinnitus or a new HL subtype
   is a YAML edit, never a new script.
2. **Release paths live in one block.** Only B1 knows where the PMBB release files are
   and what their columns are called. Everything after it reads a small set of standard
   tables. This is not for portability. It is so that the next PMBB release is a
   one-config change, and so that each block can be tested on small fixtures.
3. **Compute once what does not depend on the phenotype.** GRM, PCs, annotation masks
   depend on the release and the ancestry, not on who is a case. They are built once per
   release and reused by every phenotype (`storeDir`), which is what the posctl already
   does by hand ("P2 — what is inherited").
4. **Refusals stay refusals.** Every `REFUSING:` check in the current scripts becomes a
   process failure, not a warning. Each process also writes a small JSON report of its
   counts, and the final report is assembled from those.
5. **Thresholds are declared before running** — in the run sheet / params, recorded in the
   output, never computed from results.

---

## 2. The six blocks

```
            biobank release                    phenotypes.yaml      run sheet
                  │                                  │                  │
  ┌───────────────▼────────────────┐                 │                  │
  │ B1  INGEST  (biobank adapter)  │                 │                  │
  │  release → standard tables     │                 │                  │
  └──────┬───────────────┬─────────┘                 │                  │
         │               │                           │                  │
         │   ┌───────────▼───────────────────┐       │                  │
         │   │ B3  REFERENCE  (per release)  │       │                  │
         │   │  phenotype-independent        │       │                  │
         │   │  GRM · PCs · masks · keep     │       │                  │
         │   └───────────┬───────────────────┘       │                  │
         │               │                           │                  │
  ┌──────▼───────────────┼───────────────────────────▼──────────────────▼┐
  │ B2  COHORT  (phenotype engine)                                       │
  │  events + definition → cases / controls / exclusions + assertions    │
  └──────────────────────┬───────────────────────────────────────────────┘
                         │   one "analysis unit" = phenotype × sample filter × ancestry
  ┌──────────────────────▼───────────────────────────────────────────────┐
  │ B4  ASSOCIATION                                                      │
  │  covariate matrix → SAIGE step 1 (null model, shared by both arms)   │
  │      ├─ ExWAS:  MAF census → step 2 single-variant   [× chrom]       │
  │      └─ Burden: step 2 group test over masks         [× chrom]       │
  └──────────────────────┬───────────────────────────────────────────────┘
  ┌──────────────────────▼───────────────────────────────────────────────┐
  │ B5  AGGREGATE & QC                                                   │
  │  merge chromosomes · row-count ceilings · dedup · ACAT · bars · λ    │
  └──────────────────────┬───────────────────────────────────────────────┘
  ┌──────────────────────▼───────────────────────────────────────────────┐
  │ B6  REPORT & INTERPRET   (optional modules)                          │
  │  Manhattan/QQ · gene-set enrichment (ClinGen) · power · summary      │
  └──────────────────────────────────────────────────────────────────────┘
```

| block | depends on the phenotype? | runs | today's equivalent |
|---|---|---|---|
| B1 INGEST | no | once per release | `phase_1/scripts/00_extract_release_tables.sh` |
| B2 COHORT | **yes** | once per run sheet | `phase_1/scripts/01_cohorts.py` (both projects) |
| B3 REFERENCE | no — per release × ancestry | once, cached | `phase_2` masks, `phase_3` GRM, release PCA |
| B4 ASSOCIATION | yes | unit × chrom | `phase_4` step 1 / step 2, `exwas/phase_2` census |
| B5 AGGREGATE | yes | per unit | `phase_4/.../merge_results.py` |
| B6 REPORT | yes | per run | `phase_5`, `phase_6`, `synthesis/` |

### B1 — INGEST: the standard tables

B1's only job is to produce these. Downstream code never sees a PMBB path.

| table | columns | PMBB source |
|---|---|---|
| `events` | `person_id, date, vocabulary, code` | phecodeX conditions, phecode 1.2 conditions, OMOP `observation` (tinnitus), tumour registries |
| `persons` | `person_id, sex, age, batch, <flags…>` | `phenotype_covariates` (incl. `crep_highrisk_flag`) |
| `ancestry` | `person_id, ancestry` | `Exome/PCA/combined/..._samples_ancestries.tsv` |
| `pcs` | `person_id, ancestry, PC1..PCn, var_explained` | `Exome/PCA/<ancestry>` |
| `genotypes` | PLINK per chromosome | `plink_deduplicated/chr*` |
| `annotation` | variant → gene, consequence, scores | release VEP (+ AlphaMissense) |

Registries become events with their own vocabulary (e.g. `registry:breast`, date
optional), so "absent from the registry" is just one more code family in a rule.

### B2 — COHORT: the phenotype engine

See section 3. Output per analysis unit: `cohort_<unit>.tsv` (`IID, PHENO, ancestry`) and
`cohort_<unit>.json` (counts, exclusions by reason, by-ancestry split, assertion results).

### B3 — REFERENCE: built once per release

- **GRM** per ancestry (sparse, LD-pruned), over the whole sequenced population, not per
  cohort. That removes the current gap where cohort members were missing from a pruned
  set and SAIGE dropped them silently.
- **PC count** per ancestry at the declared variance threshold (lab convention: 80%).
- **Masks** from the annotation table. Three schemes, fixed:

  | scheme | what it is | today |
  |---|---|---|
  | `custom` | the project's own annotation: pLOF / pDM / pLOF_pDM, non-coding genes excluded, pDM = damaging and not truncating | `pmbb_hl/rare_variant/phase_2` |
  | `brava` | the BRaVa recommendations (`docs/papers/BRaVa annotation recommendations.pdf`) | `pmbb_hl_brava/phase_4/data/masks_by_chrom` |
  | `brava_am` | BRaVa plus AlphaMissense | `pmbb_hl_brava/phase_4/data/masks_am_by_chrom` |

  Each scheme gives the same three mask names, so B4 and B5 run the same way on any of
  them.

  **`syn`, the synonymous control (BRaVa category 4), always runs.** Every burden unit
  gets it, whichever schemes it asks for, and there is no switch to turn it off. It is
  the only check for structural artefacts in how cases and controls were built, and its
  expected result is nothing. A burden result is reported only next to a flat `syn`.

  **First version: masks are read, not built.** B3 takes the existing per-chromosome
  files as inputs and checks them (same refusals as today's split: no lost lines, two
  lines per gene). Rebuilding them from the release VEP inside the pipeline comes later.

  | scheme | file read in v1 |
  |---|---|
  | `custom` | `analysis/pmbb_hl/rare_variant/phase_4/data/masks_by_chrom/` |
  | `brava` | `analysis/pmbb_hl_brava/phase_4/data/masks_by_chrom/` |
  | `brava_am` | `analysis/pmbb_hl_brava/phase_4/data/masks_am_by_chrom/` |
  | `syn` | `analysis/pmbb_hl_brava/phase_4/data/syn_by_chrom/` |

### B4 — ASSOCIATION

- Covariate matrix per unit; covariates that are constant in the unit (SEX in a
  women-only cohort) are dropped **and recorded**, not silently.
- **Step 1 runs once per unit** and both arms consume it. That is the existing
  "inherited null model", made structural.
- Scatter over chromosomes is a channel `combine`, not `LSB_JOBINDEX` arithmetic.

### B5 — AGGREGATE & QC

The merge refusals from `PIPELINE.md` ("What each phase refuses on") move here verbatim:
identical headers, field counts, row counts within the census ceiling (≤0.5% short),
p ∈ (0,1]. Burden: deduplicate collapsed cells → ACAT → bars. Both arms: λ by MAF/region.

### B6 — REPORT & INTERPRET

Figures, ClinGen enrichment with a fetched-on-date + sha256 gene list, power. These are
optional and switchable, because they are the most project-specific part.

---

## 3. Defining phenotypes

### Why not a plain phecode → phenotype table

A flat table covers "code X or its children on ≥ N dates". The phenotypes we have already
run need more than that:

| need | example |
|---|---|
| codes from two vocabularies in one rule | tinnitus = phecodeX `SO_397.*` **or** OMOP observation |
| co-occurrence on the same date | bilateral = `SO_396.2` **and** `SO_396.8` on the same date |
| controls exclude a **wider** family than the cases | HL controls exclude all `SO_39x` + tinnitus obs |
| a non-code source in the control rule | BC controls also absent from the tumour registry |
| a restricted population | BC: women only |
| a sample filter as a separate arm | `bc` (no CREP) vs `bc_crep` |
| relations between phenotypes, asserted | bilateral ⊆ broad (refuse otherwise); tinnitus ∩ broad measured |

So the source of truth is a **YAML catalog**. A flat TSV is still supported as a shortcut
for the simple case (e.g. a PheWAS-style batch of hundreds of phecodes) and compiles to
the same structure.

### `assets/phenotypes.yaml`

The catalog now exists, and the file itself is the reference: its header documents the
grammar and the semantics, and each entry names the hand-run script it translates. In
outline:

```yaml
vocabularies:                      # dated or not -- a registry is membership, undated
  phecodeX: {source: conditions_phecode_x, dated: true}
  registry: {source: cancer_registries,    dated: false}
code_sets:                         # reusable exclusion sets
  ear_family:
    - {vocabulary: phecodeX,        code: SO_39,              match: prefix}
    - {vocabulary: icd_observation, code: ["388.3", "H93.1"], match: prefix}
phenotypes:
  hl_bilateral:
    case:
      same_date:
        - {vocabulary: phecodeX, code: SO_396.2}
        - {vocabulary: phecodeX, code: SO_396.8}
      min_distinct_dates: 2
    controls: {exclude: ear_family}
    assert:   [{subset_of: hl_broad}]
sample_filters:
  no_crep: {column: crep_highrisk_flag, equals: 0}
```

`match` is `exact` (default), `descendants` (`SO_396` → `SO_396`, `SO_396.*`) or
`prefix` (`SO_39` → anything starting with it). Both forms appear in the hand-run regexes.

**The grammar is deliberately small in v1:** `any_of`, `same_date`, `descendants`,
`min_distinct_dates`, `population`, `controls.exclude`, `assert` / `report`. No time
windows ("after age 18") and no negation inside a case rule. Exclusion is expressed only
through `controls.exclude` and `sample_filters`. Add to it when a phenotype needs it,
not before.

Rule semantics, fixed in one place:
- People who satisfy the case code set on fewer than `min_distinct_dates` dates are
  **excluded**, never controls (today's "one date only").
- Controls = population − anyone with **any** event in `controls.exclude` − anyone in the
  case code set at all.
- Phenotypes that share an `exclude` set share their controls **by construction** (today's
  "one control set, used by all three arms").

### The run sheet (`--input runs.csv`, nf-core style)

```csv
unit,phenotype,sample_filter,ancestries,arms,mask_schemes
hl_broad,hl_broad,,combined;EUR;AFR,exwas;burden,custom;brava;brava_am
hl_bilateral,hl_bilateral,,combined;EUR;AFR,exwas;burden,custom;brava;brava_am
tinnitus,tinnitus,,combined;EUR;AFR,exwas;burden,custom;brava;brava_am
bc,breast_cancer_female,no_crep,combined;EUR;AFR,burden,brava
bc_crep,breast_cancer_female,,combined,burden,brava
```

`phenotypes.yaml` says **what a phenotype is**; the run sheet says **what to run on it**.
`ancestries` and `mask_schemes` are optional and default to all three. The values are
validated against the fixed lists, so a typo fails at launch rather than after step 1.

---

## 4. Repository layout (nf-core template shape)

```
nextflow/
  main.nf                      entry; -entry EXWAS / BURDEN / ALL
  nextflow.config
  nextflow_schema.json         params schema → also the free "visual" form (nf-core launch / Seqera)
  assets/
    phenotypes.yaml            the catalog
    schema_input.json          run-sheet validation (nf-schema)
    masks/                     mask scheme definitions
  conf/
    base.config                resources per process label
    lpc.config                 LSF executor, epistasis_normal queue, apptainer
    biobanks/pmbb_v4.config    paths for the PMBB adapter
    test.config                tiny synthetic dataset
  workflows/
    exwas.nf  burden.nf
  subworkflows/local/
    ingest_pmbb.nf  cohort.nf  reference.nf  association.nf  aggregate.nf  report.nf
  modules/local/               one process per file
  modules/nf-core/             reuse where a module already exists (plink2 etc.)
  bin/                         python scripts the modules call (cohort engine, merge, ACAT)
  tests/                       nf-test: unit tests per module + golden tests vs pmbb_hl
  docs/
```

---

## 5. Conventions kept from nf-core

Publishing to nf-core is out of scope, but the cheap habits stay, because they help on
the LPC too:

- the template layout (section 4) and a `nextflow_schema.json` for params;
- a **small synthetic `test` profile** (a few hundred fake people, two chromosomes) that
  runs in minutes. It is the only way to test B2 to B5 without waiting on the queue;
- pinned tools per process (the SAIGE 1.5.0 SIF, `/appl/plink2-20240804`, one Python
  env), with versions written to the output;
- nf-test for each module, plus golden tests against the existing results.

---

## 6. Build order

1. ~~Skeleton + `lpc` profile + synthetic `test` profile.~~ **Done 2026-11-10.** Input
   checking (`bin/check_inputs.py`) runs; `-profile test` passes on Nextflow 26.04.6;
   `nextflow lint` is clean. Standard tables are **TSV** for now (no pyarrow in the venv).
   Revisit when B1 has to scan the 12.6 GB phecodeX file.
2. **B2 COHORT** on its own, golden-tested: must reproduce `pmbb_hl` (6,752 / 3,164 /
   2,859 cases, 50,755 shared controls) and posctl `bc` / `bc_crep` exactly.
3. B1 + B3 (reuse the existing GRM / masks first; rebuild later).
4. B4 step 1 + **ExWAS arm** → B5 → match `pmbb_hl/exwas` p-values.
5. Burden arm → match `pmbb_hl/rare_variant` and BRCA2 in posctl.
6. B6.

---

## 7. Open decisions

- [x] Phenotype rule grammar: **the v1 sketch is enough**; no time windows or negation
      until a phenotype needs them.
- [x] Ancestry cohorts: **fixed**, `combined` / `EUR` / `AFR`.
- [x] Burden mask schemes: **fixed**, `custom` / `brava` / `brava_am`.
- [x] The `syn` synonymous control: **always runs**, with every burden unit, no switch.
      The conservative choice.
- [x] B3 masks: **v1 reads the existing `*_by_chrom` files**; rebuilding from the release
      VEP is a later refinement.
- [ ] Language for `bin/` scripts: Python (as today) — and pandas vs polars for the
      106 GB annotation step.
- [ ] Pipeline name.
