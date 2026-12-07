#!/usr/bin/env bash
# Pull the VAT (variant annotation table) rows for every gene window in one streaming pass.
#   bash scripts/03_vat_extract.sh
# The VAT is one large bgzipped TSV with no index, so this is a full scan (can take an hour or more;
# run it in the background or a terminal, not a notebook cell). Variant-level only, no participant data.
# Output: out/vat_windows.tsv (header + rows of all windows in config.GENES)
set -euo pipefail
cd "$(dirname "$0")/.."
read -r VAT PROJECT WINDOWS < <(python3 -c '
import config as C
w = ",".join(f"{g[\"chrom\"]}:{g[\"start\"]}:{g[\"end\"]}" for g in C.GENES.values())
print(C.VAT, C.PROJECT, w)')
mkdir -p out
gsutil -u "$PROJECT" cat "$VAT" | zcat | awk -F'\t' -v w="$WINDOWS" '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i
          if (!("contig" in h) || !("position" in h)) { print "VAT has no contig/position columns" > "/dev/stderr"; exit 1 }
          n = split(w, W, ","); for (k=1;k<=n;k++) { split(W[k], p, ":"); C[k]=p[1]; S[k]=p[2]; E[k]=p[3] }
          print; next }
  { c=$h["contig"]; if (c !~ /^chr/) c="chr"c; pos=$h["position"]+0
    for (k=1;k<=n;k++) if (c==C[k] && pos>=S[k] && pos<=E[k]) { print; break } }' > out/vat_windows.tsv
echo "VAT rows in windows: $(($(wc -l < out/vat_windows.tsv)-1))"
