# Tinnitus (phecode 389.4) across PMBB releases — Park et al. 2021 rule

**Question.** How many PMBB participants are tinnitus cases under the definition Park et al.
(*Nat Med* 2021) used when they found `ZNF175` → tinnitus, in each PMBB release?

**Park's rule (Methods).** ICD → phecode via **Phecode Map 1.2** (R `PheWAS`); case = code on
**≥ 2 distinct dates**; 1 date only = excluded. Phecode 389.4 = ICD-9 388.3/388.30/388.31/388.32,
ICD-10 H93.1/H93.11/H93.12/H93.13/H93.19 (`analysis/chapter_2_v2/results/phecode_map12.csv`).
Pulsatile tinnitus **H93.A\*** is *not* in that map. It *is* in the newer ICD-10-CM phecode map
used by ExPRSweb (csg.sph.umich.edu/larsf/exprsweb/phecodes/389.4), so it is reported as a
sensitivity row only.

## Run

```bash
bsub -o logs/01_extract.%J.log bash scripts/01_extract_tinnitus_rows.sh   # ~10 min, scans every release
../../venv/bin/python scripts/02_count_by_code.py                          # -> results/tinnitus_389.4_by_code_by_release.tsv
```

## Result (2026-11-13)

Per-code rows = participants with **that** code on ≥ 2 distinct dates. They do **not** sum to
the case row: one person can carry several codes, and the case row pools dates across codes.

| Code | Description | F17 all | **F17 11K WES** | v1 2017 | v1 2020 | v2.0 | v2.1 | v2.2 | v2.3 | v3.0 | v4.0 |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 388.3 | Tinnitus (category) | 0 | 0 | 0 | 0 | 0 | 0 | 25 | 0 | 0 | 0 |
| 388.30 | Tinnitus, unspecified | 146 | 68 | 8 | 184 | 355 | 358 | 451 | 438 | 532 | 592 |
| 388.31 | Subjective tinnitus | 1 | 1 | 0 | 2 | 6 | 6 | 15 | 14 | 14 | 16 |
| 388.32 | Objective tinnitus | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| H93.11 | Tinnitus, right ear | 25 | 12 | 1 | 28 | 71 | 72 | 98 | 121 | 190 | 290 |
| H93.12 | Tinnitus, left ear | 36 | 15 | 1 | 43 | 109 | 110 | 147 | 163 | 240 | 350 |
| H93.13 | Tinnitus, bilateral | 72 | 31 | 2 | 85 | 222 | 224 | 318 | 384 | 612 | 1009 |
| H93.19 | Tinnitus, unspecified ear | 16 | 9 | 2 | 20 | 55 | 56 | 211 | 140 | 208 | 293 |
| **389.4 cases (Park)** | any map-1.2 code, ≥ 2 dates | **287** | **131** | **12** | **363** | **841** | **848** | **1172** | **1260** | **1820** | **2580** |
| excluded | map-1.2 code on 1 date only | 334 | 160 | 23 | 472 | 1117 | 1122 | 1237 | 1332 | 1885 | 2594 |
| sensitivity | 389.4 + H93.A\* (ExPRSweb map) | 292 | 134 | 13 | 373 | 873 | 881 | 1210 | 1307 | 1918 | 2749 |
| **controls (PheWAS)** | no 389.4 code, no exclusion-range code | **14,845** | **8,346** | **991** | **17,680** | **38,723** | **39,031** | **39,205** | **37,791** | **47,986** | **58,316** |
| excluded total | 1 date, or exclusion-range code | 1,457 | 772 | 103 | 1,977 | 4,160 | 4,197 | 3,920 | 5,204 | 7,364 | 10,029 |
| | participants in release | 16,589 | 9,249 | 1,106 | 20,020 | 43,724 | 44,076 | 44,297 | 44,255 | 57,170 | 70,925 |
| **cases with genotype** | | 131 | **131** | 12 | 363 | 841 | 841 | 1,161 | 1,243 | 1,820 | 2,580 |
| **controls with genotype** | | 8,346 | **8,346** | 991 | 17,680 | 38,723 | 38,723 | 38,687 | 37,325 | 47,986 | 58,316 |
| | participants with genotype | 9,249 | 9,249 | 1,106 | 20,020 | 43,724 | 43,724 | 43,731 | 43,702 | 57,170 | 70,925 |
| **Park cases** | Table S18 | | **118** | | | **144**† | | | | | |
| **Park controls** | Table S18 | | **9,397** | | | **5,668**† | | | | | |

H93.1 (category) and H93.A (category) are 0 everywhere and are omitted above; the full table,
including each H93.A\* code, is in `results/`.

- **Controls** follow `PheWAS::phecode_exclude`: for 389.4 the exclusion phecodes are 388, 389,
  389.1, 389.2, 389.3, 389.5. Mapped back through phecode_map + rollup, they give 185 ICD codes
  (hearing loss, other ear disorders, abnormal auditory function studies, hearing-aid Z/V codes).
  A control has none of them, and no 389.4 code, on any date.
- **Genotype** = exome `.fam` for Freeze17 / v2 / v3 / v4, and the imputed array for the v1
  releases, which have **no exome**. v2.1–v2.3 are phenotype-only refreshes and use the v2.0
  exome (43,731).
- † Park's **PMBB2 = 6,432 African-American individuals** (Regeneron exomes), a subset of v2, not
  the full release. It is placed under v2.0 for reference only.

## Reading

- **Validation.** On the F17 11K WES, every person's status (131 cases / 8,346 controls / 772
  excluded) is **identical** to `createPhenotypes` in `analysis/chapter_2_v2` NB01. The 9,322
  rows in that file are the same 9,249 people plus 73 duplicate PT_IDs (re-sequenced samples).
- **Park had more controls than we have people.** Park's 9,397 controls exceed our entire
  linkable 11K population (9,249). Park therefore phenotyped more of the 10,900 than we can link
  today, which is another sign of a different EHR pull (see below).
- **The rule of 2 costs about half.** In every release, about as many people have a single
  tinnitus date (excluded) as reach case status.
- **v4 moved the codes.** In v4.0, `condition_occurrence` keeps only pulsatile H93.A\*. Every
  map-1.2 tinnitus code is in `observation`, so a v4 pipeline reading conditions only finds
  **0** Park cases (the "condition/ICD table only" row in `results/`).
- **H93.A\* matters little.** It adds +1 to +6% of cases (+169 in v4).
- **F17 "all"** is restricted to the 16,589 PT_IDs in the Freeze17 demographics file. 336 people
  with tinnitus rows in the diagnosis file are not in it and were dropped.
- `v1 2017` is a 1,106-person release, so its counts are tiny by construction.

## Why 131 here vs 118 in Park (Freeze17 11K WES)

**Sample QC alone cannot explain it.** QC only removes people, yet Park phenotyped *more* people
than we can: 118 cases + 9,397 controls = 9,515, against 9,249 PT_IDs we can link from the 11K
WES. So Park worked from a different, earlier EHR pull, not just a QC'd subset of ours.

**An EHR cutoff reproduces the number.** The Freeze17 pull covers 01/2005 to 15/01/2020.
Restricting the 11K WES diagnoses to dates ≤ cutoff (same rule of 2):

| cutoff | 2017-06 | 2017-12 | 2018-06 | **2018-12** | 2019-06 | 2020-01 (full) |
|---|--:|--:|--:|--:|--:|--:|
| cases | 93 | 101 | 111 | **119** | 129 | 131 |

A pull ending around late 2018 gives 119 ≈ 118. This is plausible, not proven:
- The Freeze17 dates may be date-shifted for de-identification.
- Park's QC (11,451 → 10,900: coverage < 75% at 20x, missingness > 5%, heterozygosity, sex
  discordance, duplicates, relatedness closer than 3rd degree) still removes some people on top
  of the cutoff.

**Not recoverable from disk.** Freeze17 ships variant-level QC only. There is no 10,900 sample
list, no ancestry calls, and no record of the date of Park's EHR pull. To pin this down, ask
the authors (Joe Park / Ritchie lab) for (1) the 10,900 sample list and (2) the EHR pull date.

**PMBB2 in Park is not "v2".** Park's PMBB2 = 6,432 African-American individuals exome-sequenced
by Regeneron (Methods), so Table S18's 144 tinnitus cases come from that AFR set. They are not
comparable to the full v2.x release columns above.

## Why v4 differs from the `pmbb_hl` tinnitus arm (2,580 vs 2,859 cases)

Both start from the same 70,925 v4 exome participants. They use different phenotype definitions,
so neither number is an error.

| | `pmbb_hl` tinnitus arm | this table (Park rule) |
|---|--:|--:|
| cases | 2,859 | 2,580 |
| controls | 50,755 | 58,316 |
| analysable | 53,614 (53,605 tested) | 60,896 |

- **Cases.** `pmbb_hl` uses phecodeX SO_397 and all its children, plus the observation-table ICDs.
  Park uses phecode 1.2 (389.4). All 2,580 Park-rule cases are inside the 2,859. The 279 extra carry
  SO_397 children absent from map 1.2:
  - ~170 pulsatile tinnitus (SO_397.1/.11 ≈ H93.A\*; the "+ H93.A\*" row gives +169);
  - ~110 other SO_397 children (SO_397.2/.3).
  Under the Park rule, 227 of these 279 are excluded (one date) and 52 are controls.
- **Controls.** `pmbb_hl` excludes anyone with any ear-family diagnosis (SO_390–SO_398: otitis
  externa/media, Eustachian tube, vertigo, …), giving one clean control set shared by its three arms.
  The PheWAS rule excludes only phecodes 388/389.x. This removes 7,579 of our controls there;
  only 18 people go the other way.
- **53,614 → 53,605.** `pmbb_hl` phase 3 dropped 9 participants with missing age.
- **Which to use.** Use this table to compare with Park (validated against PheWAS
  `createPhenotypes`). The `pmbb_hl` arm is internally consistent but not directly comparable to Park.

## Caveats

- Park mapped ICD-10 → ICD-9 (CMS GEMs) and then applied the map. Here ICD-10 is mapped
  directly (map 1.2 ICD-10-CM rows). For 389.4 both routes land on the same codes.
- Counts are over each release's full phenotype population, not its exome subset; only F17 is
  shown both ways.
- Control-exclusion ranges (PheWAS) do not affect case counts and are not applied here.
