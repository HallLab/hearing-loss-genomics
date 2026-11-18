#!/usr/bin/env python3
"""
Check the catalog and the run sheet before anything is submitted.

WHY FIRST. Every mistake this catches would otherwise surface after the null models
have been fitted -- an hour into the queue for a typo. A misspelled ancestry, a
phenotype that is not in the catalog, a code set nobody defined: all refused here.

WHAT IT WRITES. units.json -- one entry per run-sheet row with every default filled in,
so later blocks never re-derive a default and never disagree about one. Burden units
carry the synonymous control in `control_masks` whether or not anyone asked for it
(ARCHITECTURE.md: `syn` always runs).
"""
import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

import yaml

ANCESTRIES = ["combined", "EUR", "AFR"]
ARMS = ["exwas", "burden"]
MASK_SCHEMES = ["custom", "brava", "brava_am"]
CONTROL_MASKS = ["syn"]

MATCHES = {"exact", "descendants", "prefix"}
SEXES = {"female", "male"}
COLUMNS = ["unit", "phenotype", "sample_filter", "ancestries", "arms", "mask_schemes"]
UNIT_NAME = re.compile(r"^[a-z][a-z0-9_]*$")


class Refusal(Exception):
    pass


def refuse(msg):
    raise Refusal(msg)


def check_ref(ref, vocabularies, where):
    if not isinstance(ref, dict):
        refuse(f"{where}: a code reference must be a mapping, got {ref!r}")
    unknown = set(ref) - {"vocabulary", "code", "match"}
    if unknown:
        refuse(f"{where}: unknown keys {sorted(unknown)}")
    if ref.get("vocabulary") not in vocabularies:
        refuse(f"{where}: vocabulary {ref.get('vocabulary')!r} is not declared "
               f"(declared: {sorted(vocabularies)})")
    code = ref.get("code")
    codes = code if isinstance(code, list) else [code]
    if not codes or not all(isinstance(c, str) and c for c in codes):
        refuse(f"{where}: code must be a non-empty string or list of strings -- quote "
               f"numeric codes, or YAML reads 174.10 as the float 174.1")
    if ref.get("match", "exact") not in MATCHES:
        refuse(f"{where}: match must be one of {sorted(MATCHES)}")


def check_catalog(cat):
    for key in ("vocabularies", "code_sets", "phenotypes"):
        if not isinstance(cat.get(key), dict) or not cat[key]:
            refuse(f"catalog: missing or empty section {key!r}")
    vocabularies = cat["vocabularies"]
    for name, v in vocabularies.items():
        if not isinstance(v, dict) or "source" not in v or not isinstance(v.get("dated"), bool):
            refuse(f"vocabulary {name}: needs `source` and a boolean `dated`")
    undated = {n for n, v in vocabularies.items() if not v["dated"]}

    for name, refs in cat["code_sets"].items():
        if not isinstance(refs, list) or not refs:
            refuse(f"code set {name}: must be a non-empty list of code references")
        for i, ref in enumerate(refs):
            check_ref(ref, vocabularies, f"code set {name}[{i}]")

    phenotypes = cat["phenotypes"]
    for name, p in phenotypes.items():
        where = f"phenotype {name}"
        unknown = set(p) - {"population", "case", "controls", "assert", "report"}
        if unknown:
            refuse(f"{where}: unknown keys {sorted(unknown)}")

        pop = p.get("population", {})
        if set(pop) - {"sex"} or ("sex" in pop and pop["sex"] not in SEXES):
            refuse(f"{where}: population supports only sex: {sorted(SEXES)}")

        case = p.get("case")
        if not isinstance(case, dict):
            refuse(f"{where}: needs a case rule")
        kinds = [k for k in ("any_of", "same_date") if k in case]
        if len(kinds) != 1:
            refuse(f"{where}: the case rule needs exactly one of any_of / same_date")
        if set(case) - {kinds[0], "min_distinct_dates"}:
            refuse(f"{where}: unknown case keys {sorted(set(case) - {kinds[0], 'min_distinct_dates'})}")
        refs = case[kinds[0]]
        if not isinstance(refs, list) or not refs:
            refuse(f"{where}: {kinds[0]} must be a non-empty list")
        if kinds[0] == "same_date" and len(refs) < 2:
            refuse(f"{where}: same_date with one reference is any_of -- write it that way")
        for i, ref in enumerate(refs):
            check_ref(ref, vocabularies, f"{where} case[{i}]")
            if ref["vocabulary"] in undated:
                refuse(f"{where}: case rule uses undated vocabulary {ref['vocabulary']!r}; "
                       f"a case needs distinct dates")
        mdd = case.get("min_distinct_dates")
        if not isinstance(mdd, int) or isinstance(mdd, bool) or mdd < 1:
            refuse(f"{where}: min_distinct_dates must be an integer >= 1 (stated, not defaulted)")

        exclude = (p.get("controls") or {}).get("exclude")
        if exclude not in cat["code_sets"]:
            refuse(f"{where}: controls.exclude must name a code set, got {exclude!r}")

        for key, rel in (("assert", "subset_of"), ("report", "overlap_with")):
            for item in p.get(key, []):
                if set(item) != {rel}:
                    refuse(f"{where}: {key} entries take only {rel}")
                other = item[rel]
                if other not in phenotypes or other == name:
                    refuse(f"{where}: {key} {rel} {other!r} is not another catalog phenotype")
                if p.get("population", {}) != phenotypes[other].get("population", {}):
                    refuse(f"{where}: {key} {rel} {other!r} has a different population, "
                           f"so the comparison would measure the population")

    for name, f in (cat.get("sample_filters") or {}).items():
        if not isinstance(f, dict) or set(f) != {"column", "equals"}:
            refuse(f"sample filter {name}: needs exactly `column` and `equals`")


def split_list(value, allowed, field, row, default):
    if value.strip() == "":
        return list(default)
    items = [v.strip() for v in value.split(";")]
    bad = [v for v in items if v not in allowed]
    if bad:
        refuse(f"run sheet row {row}: {field} {bad} not in the fixed list {allowed}")
    if len(set(items)) != len(items):
        refuse(f"run sheet row {row}: {field} repeats a value")
    # Fixed order, whatever the sheet's: units.json is compared across runs.
    return [v for v in allowed if v in items]


def resolve_runs(path, cat):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames != COLUMNS:
            refuse(f"run sheet: columns must be exactly {COLUMNS}, got {reader.fieldnames}")
        rows = list(reader)
    if not rows:
        refuse("run sheet: no rows")

    units, seen = [], set()
    for n, r in enumerate(rows, start=2):
        unit = r["unit"].strip()
        if not UNIT_NAME.match(unit):
            refuse(f"run sheet row {n}: unit {unit!r} must be lower_snake_case")
        if unit in seen:
            refuse(f"run sheet row {n}: unit {unit!r} appears twice")
        seen.add(unit)

        pheno = r["phenotype"].strip()
        if pheno not in cat["phenotypes"]:
            refuse(f"run sheet row {n}: phenotype {pheno!r} is not in the catalog")
        sfilter = r["sample_filter"].strip() or None
        if sfilter and sfilter not in (cat.get("sample_filters") or {}):
            refuse(f"run sheet row {n}: sample_filter {sfilter!r} is not in the catalog")

        arms = split_list(r["arms"], ARMS, "arms", n, default=[])
        if not arms:
            refuse(f"run sheet row {n}: arms is empty -- name exwas, burden or both")
        if "burden" in arms:
            schemes = split_list(r["mask_schemes"], MASK_SCHEMES, "mask_schemes", n,
                                 default=MASK_SCHEMES)
        elif r["mask_schemes"].strip():
            refuse(f"run sheet row {n}: mask_schemes given but burden is not in arms")
        else:
            schemes = []

        units.append({
            "unit": unit,
            "phenotype": pheno,
            "sample_filter": sfilter,
            "ancestries": split_list(r["ancestries"], ANCESTRIES, "ancestries", n,
                                     default=ANCESTRIES),
            "arms": arms,
            "mask_schemes": schemes,
            "control_masks": list(CONTROL_MASKS) if "burden" in arms else [],
        })
    return units


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--phenotypes", required=True, type=Path)
    ap.add_argument("--runs", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()

    try:
        cat = yaml.safe_load(a.phenotypes.read_text())
        check_catalog(cat)
        units = resolve_runs(a.runs, cat)
    except Refusal as e:
        sys.exit(f"REFUSING: {e}")

    out = {
        "catalog_sha256": hashlib.sha256(a.phenotypes.read_bytes()).hexdigest(),
        "runs_sha256": hashlib.sha256(a.runs.read_bytes()).hexdigest(),
        "units": units,
    }
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    for u in units:
        masks = ",".join(u["mask_schemes"] + u["control_masks"]) or "-"
        print(f"{u['unit']:<14} {u['phenotype']:<22} filter={u['sample_filter'] or '-':<8} "
              f"{','.join(u['ancestries']):<17} {','.join(u['arms']):<13} masks={masks}")


if __name__ == "__main__":
    main()
