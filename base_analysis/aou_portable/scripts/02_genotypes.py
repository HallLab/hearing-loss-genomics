"""Non-reference genotypes in one gene window from the AoU exome split MatrixTable (Hail).

    python scripts/02_genotypes.py ZNF175        (or TCOF1)

Output (stays in the Workbench):
  out/<gene>_carriers.tsv   person_id, key (chr:pos:ref:alt, chr without "chr"), n_alt   -- non-ref calls only
  out/<gene>_variants.tsv   key, AC, AN, AF, n_called                                   -- variant-level
  out/<gene>_samples.txt    every sample in the callset (the genotyped population)
Keys use the PMBB convention (19:pos:ref:alt) so the mask code is shared.
"""
import sys
from pathlib import Path
import hail as hl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import config as C

gene = sys.argv[1]
g = C.GENES[gene]
Path(C.OUT).mkdir(exist_ok=True)
hl.init(default_reference="GRCh38", idempotent=True)

mt = hl.read_matrix_table(C.EXOME_MT)
mt = hl.filter_intervals(mt, [hl.parse_locus_interval(f"{g['chrom']}:{g['start']}-{g['end'] + 1}")])
mt = mt.annotate_rows(key=hl.delimit([mt.locus.contig.replace("chr", ""), hl.str(mt.locus.position),
                                      mt.alleles[0], mt.alleles[1]], ":"))
mt = mt.annotate_rows(cs=hl.agg.call_stats(mt.GT, mt.alleles))
rows = mt.rows()
rows.select(key=rows.key, AC=rows.cs.AC[1], AN=rows.cs.AN, AF=rows.cs.AF[1],
            n_called=hl.int(rows.cs.AN / 2)).key_by().drop("locus", "alleles") \
    .export(f"{C.OUT}/{gene}_variants.tsv")

e = mt.entries()
e = e.filter(hl.is_defined(e.GT) & (e.GT.n_alt_alleles() > 0))
e.select(person_id=e.s, key=e.key, n_alt=e.GT.n_alt_alleles()).key_by().drop("locus", "alleles", "s") \
    .export(f"{C.OUT}/{gene}_carriers.tsv")

Path(f"{C.OUT}/{gene}_samples.txt").write_text("\n".join(mt.s.collect()) + "\n")
print(gene, "variants:", mt.count_rows(), "samples:", mt.count_cols())
