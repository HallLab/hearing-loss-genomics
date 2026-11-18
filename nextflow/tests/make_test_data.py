#!/usr/bin/env python3
"""
Write the synthetic standard tables the `test` profile runs on.

THE EXPECTED ANSWER IS WRITTEN BY HAND, NOT COMPUTED. Every person follows a scenario,
and each scenario states what it must be for each phenotype -- case, control, excluded,
or outside the population. Deriving the expectation from the same rules B2 implements
would test nothing; these were written against the rules as stated in
assets/phenotypes.yaml and in the two 01_cohorts.py scripts it translates.

Each scenario pins one rule, and the boundary cases are the point: same date vs split
dates for bilateral, the observation-only tinnitus, a code that sits just outside a
prefix, an undated diagnosis (dropped, so still a control), an undated registry entry
(kept, so not a control).

Deterministic: rerunning rewrites the same bytes. Output, next to this script:

    data/events.tsv            person_id, date, vocabulary, code    (date may be empty)
    data/persons.tsv           person_id, sex, age, batch, crep_highrisk_flag
    data/ancestry.tsv          person_id, ancestry   -- the sequenced population
    data/expected_cohorts.tsv  person_id, phenotype, status
    data/runs.csv              the run sheet the test profile uses
"""
from pathlib import Path

OUT = Path(__file__).resolve().parent / "data"

D1, D2, D3, D4 = "2018-01-10", "2018-06-02", "2019-03-15", "2020-11-30"
NODATE = ""
ANCESTRIES = ["EUR", "AFR", "AMR"]   # AMR: in `combined` only, never in EUR or AFR

HL = ["hl_broad", "hl_bilateral", "tinnitus"]
BC = "breast_cancer_female"
C, K, X, O = "case", "control", "excluded", "outside"


def px(code, date):
    return ("phecodeX", code, date)


def p12(code, date):
    return ("phecode12", code, date)


def obs(code, date):
    return ("icd_observation", code, date)


def reg(code, date):
    return ("registry", code, date)


# name, events, (hl_broad, hl_bilateral, tinnitus)
# Run for both sexes and every ancestry; breast expectation is control for women,
# outside for men, since none of these carry a breast event.
HL_SCENARIOS = [
    ("none",               [],                                          (K, K, K)),
    ("broad_two_dates",    [px("SO_396.1", D1), px("SO_396.1", D2)],    (C, X, X)),
    ("broad_one_date",     [px("SO_396", D1), px("SO_396", D1)],        (X, X, X)),
    ("bilateral",          [px("SO_396.2", D1), px("SO_396.8", D1),
                            px("SO_396.2", D2), px("SO_396.8", D2)],    (C, C, X)),
    # Both codes, never on the same date: the looser reading would call this bilateral.
    ("bilateral_split",    [px("SO_396.2", D1), px("SO_396.8", D2),
                            px("SO_396.2", D3), px("SO_396.8", D4)],    (C, X, X)),
    ("bilateral_once",     [px("SO_396.2", D1), px("SO_396.8", D1),
                            px("SO_396.2", D2)],                        (C, X, X)),
    ("tinnitus_phecode",   [px("SO_397", D1), px("SO_397.1", D2)],      (X, X, C)),
    # The source PMBB v4 moved 89% of tinnitus into.
    ("tinnitus_obs_only",  [obs("H93.13", D1), obs("388.31", D2)],      (X, X, C)),
    ("tinnitus_mixed",     [px("SO_397", D1), obs("H93.19", D2)],       (X, X, C)),
    ("tinnitus_one_date",  [obs("H93.13", D1), obs("H93.13", D1),
                            px("SO_397", D1)],                          (X, X, X)),
    ("broad_and_tinnitus", [px("SO_396.2", D1), px("SO_396.2", D2),
                            px("SO_397", D1), px("SO_397", D3)],        (C, X, C)),
    ("other_ear",          [px("SO_391", D1), px("SO_391", D2)],        (X, X, X)),
    # Inherited: rows with no date are dropped first, so this person is a control.
    ("undated_ear",        [px("SO_391", NODATE)],                      (K, K, K)),
    # Just outside the SO_39 prefix and the 388.3 / H93.1 prefixes.
    ("outside_prefix",     [px("SO_400", D1), px("SO_400", D2),
                            obs("388.2", D1), obs("H93.2", D3)],        (K, K, K)),
]

# name, sex, events, breast expectation. HL expectation is all controls.
BC_SCENARIOS = [
    ("bc_case",            "female", [p12("174.11", D1), p12("174.1", D2)],       C),
    ("bc_one_date",        "female", [p12("174.1", D1)],                          X),
    ("bc_other_174",       "female", [p12("174.2", D1), p12("174.2", D2)],        X),
    # 174.12 is a descendant of 174 (excluded from controls) but not a case code.
    ("bc_sibling_code",    "female", [p12("174.12", D1), p12("174.12", D2)],      X),
    # Registry is membership, undated: excludes from the controls, cannot make a case.
    ("bc_registry_only",   "female", [reg("breast", NODATE)],                     X),
    ("bc_case_and_reg",    "female", [p12("174.1", D1), p12("174.1", D3),
                                      reg("breast", D1)],                          C),
    # A dated vocabulary with no date is dropped -- still a control.
    ("bc_undated",         "female", [p12("174.1", NODATE)],                      K),
    ("bc_male",            "male",   [p12("174.1", D1), p12("174.1", D2)],        O),
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    events, persons, ancestry, expected = [], [], [], []
    n = 0

    def add(scen, sex, crep, evs, exp_hl, exp_bc, sequenced=True):
        nonlocal n
        for anc in ANCESTRIES:
            n += 1
            pid = f"TEST{n:04d}"
            persons.append((pid, sex, str(40 + n % 37), str(1 + n % 3), str(crep)))
            if sequenced:
                ancestry.append((pid, anc))
            for vocab, code, date in evs:
                events.append((pid, date, vocab, code))
            for ph, st in zip(HL, exp_hl):
                expected.append((pid, ph, st if sequenced else O, scen))
            expected.append((pid, BC, exp_bc if sequenced else O, scen))

    for scen, evs, exp in HL_SCENARIOS:
        for sex in ("female", "male"):
            add(scen, sex, 0, evs, exp, K if sex == "female" else O)
    for scen, sex, evs, exp in BC_SCENARIOS:
        add(scen, sex, 0, evs, (K, K, K), exp)

    # CREP: the same people as the plain scenarios, flagged. Their expectation does not
    # change -- the flag is a run-sheet filter, applied on top.
    add("crep_none", "female", 1, [], (K, K, K), K)
    add("crep_bc_case", "female", 1, [p12("174.11", D1), p12("174.1", D2)], (K, K, K), C)

    # Not in the ancestry table means not sequenced: outside every cohort, whatever
    # their diagnoses.
    add("not_sequenced", "female", 0, [px("SO_396", D1), px("SO_396", D2)],
        (C, X, X), C, sequenced=False)

    def write(name, header, rows):
        with open(OUT / name, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")

    write("events.tsv", ["person_id", "date", "vocabulary", "code"], events)
    write("persons.tsv", ["person_id", "sex", "age", "batch", "crep_highrisk_flag"], persons)
    write("ancestry.tsv", ["person_id", "ancestry"], ancestry)
    write("expected_cohorts.tsv", ["person_id", "phenotype", "status", "scenario"], expected)
    (OUT / "runs.csv").write_text(
        "unit,phenotype,sample_filter,ancestries,arms,mask_schemes\n"
        "hl_broad,hl_broad,,,exwas;burden,\n"
        "hl_bilateral,hl_bilateral,,,exwas;burden,\n"
        "tinnitus,tinnitus,,,exwas;burden,\n"
        "bc,breast_cancer_female,no_crep,,burden,brava\n"
        "bc_crep,breast_cancer_female,,combined,burden,brava\n")

    print(f"{len(persons)} persons ({len(ancestry)} sequenced), {len(events)} events -> {OUT}")


if __name__ == "__main__":
    main()
