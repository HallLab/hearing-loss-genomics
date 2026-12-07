"""Settings for the All of Us (AoU) run. The only file to edit in the Workbench.

Every gs:// path below follows the AoU CDR v8 layout. Run scripts/00_discover.py first: it checks
each path, lists what the CDR actually ships and prints the VAT columns, so wrong paths fail
early instead of mid-run.
"""
import os

CDR = os.environ.get("WORKSPACE_CDR", "")          # BigQuery dataset, set by the Workbench
BUCKET = os.environ.get("WORKSPACE_BUCKET", "")    # workspace bucket (results that stay in AoU)
PROJECT = os.environ.get("GOOGLE_PROJECT", "")     # billing project for requester-pays gs:// reads
OUT = "out"                                        # local working dir (inside the app, never exported)

V = "v8"   # TODO: set to the CDR version of the workspace (screenshot says v9); then run 00_discover.py
ROOT = f"gs://fc-aou-datasets-controlled/{V}/wgs/short_read/snpindel"
EXOME_MT = f"{ROOT}/exome/splitMT/hail.mt"                          # multi-allelics split, GRCh38
ANCESTRY = f"{ROOT}/aux/ancestry/ancestry_preds.tsv"                # research_id, ancestry_pred, pca_features (16)
RELATED = f"{ROOT}/aux/relatedness/relatedness_flagged_samples.tsv" # one per related pair to drop
VAT = f"{ROOT}/aux/vat/vat_complete.bgz.tsv.gz"                     # variant annotation table

# Gene windows (GRCh38; same as the PMBB runs)
GENES = {
    "ZNF175": {"chrom": "chr19", "start": 51571283, "end": 51592510, "phenotype": "tinnitus_389_4"},
    "TCOF1": {"chrom": "chr5", "start": 150357538, "end": 150400408, "phenotype": "hl_389"},
}

# Park et al. 2021 model
ANCESTRIES = ["eur", "afr"]      # AoU ancestry_pred labels; Park tested EUR and AFR
N_PCS = 10
AGE_REFERENCE_YEAR = 2024        # TODO: year of the CDR cutoff; age = this - year_of_birth
MIN_CELL = 20                    # AoU dissemination rule: no count 1-19 leaves the Workbench
