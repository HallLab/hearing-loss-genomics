"""Check the AoU inputs before running anything. Prints only metadata (paths, columns, row counts).

    python scripts/00_discover.py
"""
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as C


def gs(*args):
    """gsutil with the workspace project as requester-pays billing project"""
    r = subprocess.run(["gsutil", "-u", C.PROJECT, *args], capture_output=True, text=True)
    return r.returncode, (r.stdout or r.stderr).strip()


print("WORKSPACE_CDR    :", C.CDR or "NOT SET")
print("WORKSPACE_BUCKET :", C.BUCKET or "NOT SET")

print("\n-- CDR folders available --")
print(gs("ls", "gs://fc-aou-datasets-controlled/")[1])
print(gs("ls", f"{C.ROOT}/")[1])
print(gs("ls", f"{C.ROOT}/aux/")[1])

for name in ["EXOME_MT", "ANCESTRY", "RELATED", "VAT"]:
    path = getattr(C, name)
    rc, txt = gs("ls", path.rstrip("/") + ("/" if path.endswith(".mt") else ""))
    print(f"\n{name}: {'OK' if rc == 0 else 'MISSING'}  {path}")
    if rc != 0:
        print("   ", txt.splitlines()[-1] if txt else "")

print("\n-- headers --")
for name in ["ANCESTRY", "RELATED"]:
    rc, txt = gs("cat", "-r", "0-400", getattr(C, name))
    print(name, ":", txt.splitlines()[0] if rc == 0 and txt else "unreadable")
head = subprocess.run(f"gsutil -u {C.PROJECT} cat -r 0-200000 {C.VAT} | zcat 2>/dev/null | head -1", shell=True,
                      capture_output=True, text=True).stdout.strip().split("\t")
print("VAT columns (", len(head), "):\n  " + "\n  ".join(head))

if C.CDR:
    from google.cloud import bigquery
    bq = bigquery.Client()
    for t in ["person", "condition_occurrence", "observation"]:
        n = list(bq.query(f"SELECT COUNT(*) n FROM `{C.CDR}.{t}`").result())[0].n
        print(f"BigQuery {t}: {n:,} rows")
