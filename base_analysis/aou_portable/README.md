# ZNF175 × tinnitus and TCOF1 × hearing loss in All of Us (portable scripts)

These scripts replicate the PMBB runs (`../znf175_burden`, `../tcof1`) on an independent cohort. They run inside the
AoU Researcher Workbench. The only file to edit is `config.py`. Everything else follows the PMBB logic:
- the same phecode rule and ICD lists;
- the same Park and Hui masks, translated to VEP consequences;
- the same Firth / CMH model.

## Before running

1. **Workspace purpose.** Run this in a workspace whose declared research purpose covers hearing loss and tinnitus
   genetics. AoU audits that work matches the stated purpose.
2. **Small cells.** No count between 1 and 19 may leave the Workbench, in files, figures or screenshots. Only
   `out/<gene>_burden_export.tsv` (with "<20") is fit to bring out. Within a row, the three carrier counts are hidden
   together, so none can be recovered by subtraction. Across rows (joint − one ancestry = the other) this is not
   guaranteed: review the export file by eye before it leaves.
3. **Copy into the app.** Put this folder in the app (git clone, or upload). `codes/phecodes.json` is public
   (Phecode Map 1.2); none of the files carry PMBB data.

## Run (ZNF175 first)

```bash
python scripts/00_discover.py               # check paths, CDR version, VAT columns; fix config.py
python scripts/01_labels.py tinnitus_389_4  # BigQuery -> out/labels_tinnitus_389_4.tsv
python scripts/02_genotypes.py ZNF175       # Hail, exome split MT -> carriers / variants / samples
bash   scripts/03_vat_extract.sh            # one full VAT scan for all gene windows (slow; run once)
python scripts/04_masks.py ZNF175           # Park / Hui masks
python scripts/05_model_input.py ZNF175
Rscript scripts/06_firth.R ZNF175           # -> out/ZNF175_burden_full.tsv, out/ZNF175_burden_export.tsv
```

For TCOF1: run `01_labels.py hl_389`, then steps 02, 04, 05 and 06 with `TCOF1`. Step 03 already covers both windows.

## Open points

- **CDR paths.** The gs:// paths follow the v8 layout, and the workspace is on v9. `00_discover.py` checks them.
- **VAT columns.** `04_masks.py` stops with the column list if names differ. The gnomAD in the VAT is whatever the
  CDR ships, likely genomes rather than gnomAD v2 exomes.
- **BRaVa is not here.** It needs LOFTEE and AlphaMissense, which the VAT does not carry. It needs a VEP + LOFTEE
  run on the variants in the windows.
- **Age** is `AGE_REFERENCE_YEAR` minus year of birth, as for Freeze17. AoU has no single sampling date.

`scripts/make_codes.py` rebuilds `codes/phecodes.json` on LPC from the PheWAS map exports.
