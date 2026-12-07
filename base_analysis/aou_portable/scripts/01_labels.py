"""Case / control labels from the AoU OMOP CDR, PheWAS rule (same as the PMBB runs).

    python scripts/01_labels.py tinnitus_389_4      (or hl_389)

Rows: every ICD9CM / ICD10CM source code in condition_occurrence AND observation (PMBB v4 taught us that
tinnitus codes can sit in observation). Codes from codes/phecodes.json (public Phecode Map 1.2).
  case     = any case code on >= 2 distinct dates (dates pooled across codes)
  control  = no case code and no exclusion-range code on any date
  excluded = the rest (one date only, or exclusion-range code)
Population = everyone in `person`; restriction to sequenced participants happens in 04.

Output: out/labels_<phenotype>.tsv (person_id, status). Stays in the Workbench.
"""
import json
import sys
from pathlib import Path
import pandas as pd
from google.cloud import bigquery

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import config as C

ph = sys.argv[1]
codes = json.loads((ROOT / "codes/phecodes.json").read_text())[ph]
allc = {tuple(c) for c in codes["case"] + codes["exclude"]}
values = ",".join(f"('{v}','{c}')" for v, c in sorted(allc))

sql = f"""
WITH codes AS (SELECT * FROM UNNEST([STRUCT<vocab STRING, code STRING> {values}])),
src AS (
  SELECT person_id, condition_start_date AS d, condition_source_concept_id AS cid FROM `{C.CDR}.condition_occurrence`
  UNION ALL
  SELECT person_id, observation_date AS d, observation_source_concept_id AS cid FROM `{C.CDR}.observation`)
SELECT DISTINCT s.person_id, s.d AS date, c.vocabulary_id AS vocab, c.concept_code AS code
FROM src s JOIN `{C.CDR}.concept` c ON s.cid = c.concept_id
JOIN codes k ON k.vocab = c.vocabulary_id AND k.code = c.concept_code
"""
bq = bigquery.Client()
ev = bq.query(sql).to_dataframe()
pop = bq.query(f"SELECT person_id FROM `{C.CDR}.person`").to_dataframe().person_id

case_set = {tuple(c) for c in codes["case"]}
ev["is_case"] = [(v, c) in case_set for v, c in zip(ev.vocab, ev.code)]
nd = ev[ev.is_case].drop_duplicates(["person_id", "date"]).groupby("person_id").size()
cases = set(nd[nd >= 2].index)
not_ctrl = set(ev.person_id)                       # any case or exclusion-range code, any date
lab = pd.DataFrame({"person_id": pop})
lab["status"] = "excluded"
lab.loc[~lab.person_id.isin(not_ctrl), "status"] = "control"
lab.loc[lab.person_id.isin(cases), "status"] = "case"
Path(C.OUT).mkdir(exist_ok=True)
lab.to_csv(f"{C.OUT}/labels_{ph}.tsv", sep="\t", index=False)
print(ph, lab.status.value_counts().to_dict(), f"| 1-date only: {int((nd == 1).sum())}")
print("rows by source vocabulary:", ev.drop_duplicates(["person_id", "vocab"]).vocab.value_counts().to_dict())
