#!/bin/bash

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/06-mesa_vqtl

IN_DIR="results/"
OUT_FILE="results/all_cis_vqtl_results_combined.txt"

rm -f "$OUT_FILE" "${OUT_FILE}.gz"

mapfile -t FILES < <(find "$IN_DIR" -maxdepth 2 -type f -name "chr*_OID*_*.vqtl" | sort)

echo "Found ${#FILES[@]} files to concatenate"

awk -v OFS='\t' '
    FNR == 1 {
        n = split(FILENAME, pathparts, "/")
        bn = pathparts[n]

        split(bn, parts, "_")
        chr     = parts[1]
        OlinkID = parts[2]
        gene    = parts[3]
        sub(/\.vqtl$/, "", gene)

        if (!header_written) {
            print $0, "OlinkID", "gene", "source_file"
            header_written = 1
        }
        next
    }
    {
        print $0, OlinkID, gene, FILENAME
    }
' "${FILES[@]}" > "$OUT_FILE"

echo "Done. Combined file: $OUT_FILE"
wc -l "$OUT_FILE"

gzip "$OUT_FILE"
