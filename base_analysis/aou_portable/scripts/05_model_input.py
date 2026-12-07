"""Person-level model table for one gene: label, ancestry, PCs, age, sex, burden per mask.

    python scripts/05_model_input.py ZNF175        (or TCOF1)

  population  exome-sequenced (02 samples), minus the AoU relatedness-flagged list, ancestry in config.ANCESTRIES
  ancestry    ancestry_preds.tsv ancestry_pred; PCs = first N_PCS of its pca_features
  age / sex   person.year_of_birth (age = AGE_REFERENCE_YEAR - year), sex_at_birth (male = 1; other / unknown dropped)
  burden      number of qualifying alleles per mask (additive)

Output: out/<gene>_model.tsv (stays in the Workbench).
"""
import ast
import io
import subprocess
import sys
from pathlib import Path
import pandas as pd
from google.cloud import bigquery

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import config as C

gene = sys.argv[1]
ph = C.GENES[gene]["phenotype"]
PCS = [f"PC{i}" for i in range(1, C.N_PCS + 1)]


def gcat(path):
    return subprocess.run(["gsutil", "-u", C.PROJECT, "cat", path], capture_output=True, text=True, check=True).stdout


seq = set(Path(f"{C.OUT}/{gene}_samples.txt").read_text().split())
anc = pd.read_csv(io.StringIO(gcat(C.ANCESTRY)), sep="\t", dtype={"research_id": str})
pcs = pd.DataFrame(anc.pca_features.map(ast.literal_eval).tolist()).iloc[:, :C.N_PCS]
pcs.columns = PCS
anc = pd.concat([anc[["research_id", "ancestry_pred"]].rename(columns={"research_id": "id", "ancestry_pred": "anc"}), pcs], axis=1)
rel = set(pd.read_csv(io.StringIO(gcat(C.RELATED)), sep="\t", dtype=str).iloc[:, 0])

per = bigquery.Client().query(f"""
  SELECT CAST(p.person_id AS STRING) id, p.year_of_birth, c.concept_name sex
  FROM `{C.CDR}.person` p LEFT JOIN `{C.CDR}.concept` c ON p.sex_at_birth_concept_id = c.concept_id""").to_dataframe()
per = per[per.sex.isin(["Male", "Female"])]
per["sex"] = (per.sex == "Male").astype(int)
per["age"] = C.AGE_REFERENCE_YEAR - per.year_of_birth
per["age2"] = per.age ** 2

lab = pd.read_csv(f"{C.OUT}/labels_{ph}.tsv", sep="\t", dtype={"person_id": str})
lab = lab[lab.status.isin(["case", "control"])].rename(columns={"person_id": "id"})
lab["y"] = (lab.status == "case").astype(int)

d = lab[["id", "y"]].merge(per[["id", "age", "age2", "sex"]], on="id").merge(anc, on="id")
steps = {"labelled case/control": len(lab), "with age/sex/ancestry": len(d)}
d = d[d.id.isin(seq)]; steps["exome-sequenced"] = len(d)
d = d[~d.id.isin(rel)]; steps["unrelated"] = len(d)
d = d[d.anc.isin(C.ANCESTRIES)]; steps["in " + "+".join(C.ANCESTRIES)] = len(d)

masks = pd.read_csv(f"{C.OUT}/{gene}_masks.tsv", sep="\t", dtype={"key": str})
car = pd.read_csv(f"{C.OUT}/{gene}_carriers.tsv", sep="\t", dtype={"person_id": str, "key": str})
M = [c for c in masks.columns if c != "key"]
for m in M:
    keys = set(masks.loc[masks[m].astype(str) == "True", "key"])
    b = car[car.key.isin(keys)].groupby("person_id").n_alt.sum()
    d[m] = d.id.map(b).fillna(0).astype(int)
d[["id", "y", "anc", "age", "age2", "sex"] + PCS + M].to_csv(f"{C.OUT}/{gene}_model.tsv", sep="\t", index=False)
for k, n in steps.items():
    print(f"{k:>26}: {n:,}")
