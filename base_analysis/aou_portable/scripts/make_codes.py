"""Build the ICD code lists (public Phecode Map 1.2, R PheWAS) that the AoU scripts use. Run on LPC.

Output: codes/phecodes.json = {phenotype: {"case": [...], "exclude": [...]}}
  tinnitus_389_4 : case = ICD codes mapped to 389.4 (Park); exclude = PheWAS::phecode_exclude for 389.4
                   (388, 389, 389.1, 389.2, 389.3, 389.5), rolled up, plus 389.4 itself
  hl_389         : case = ICD codes rolling up to 389; exclude = 388 + 389.x
Identical code sets to ../tinnitus_park_codes/scripts/02_count_by_code.py and ../tcof1/scripts/01_hl_labels.py.
"""
import json
from pathlib import Path
import pandas as pd

M = Path("/project/hall/analysis/hearing-loss-genomics/analysis/chapter_2_v2/results")
m = pd.read_csv(M / "phecode_map12.csv", dtype=str)
r = pd.read_csv(M / "phecode_rollup_map.csv", dtype=str).rename(columns={"code": "phecode"})
mr = m.merge(r, on="phecode")


def codes(phecodes):
    s = mr[mr.phecode_unrolled.isin(phecodes)]
    return sorted(set(zip(s.vocabulary_id, s.code)))


HL = {"388", "389", "389.1", "389.2", "389.3", "389.4", "389.5"}
out = {
    "tinnitus_389_4": {"case": codes({"389.4"}), "exclude": codes(HL)},
    "hl_389": {"case": codes({"389"}), "exclude": codes(HL)},
}
dst = Path(__file__).resolve().parents[1] / "codes/phecodes.json"
dst.write_text(json.dumps(out, indent=1))
for k, v in out.items():
    print(k, "case", len(v["case"]), "exclude", len(v["exclude"]))
