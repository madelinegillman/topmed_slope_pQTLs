#!/bin/bash

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/

RES_TYPE="time_interaction"
# Directory containing the files (adjust as needed)
IN_DIR="02-mesa_gmmat_magee/results/${RES_TYPE}"
OUT_FILE="02-mesa_gmmat_magee/results/${RES_TYPE}/all_cis_results_combined.txt"


rm -f "$OUT_FILE" "${OUT_FILE}.gz"

mapfile -t FILES < <(find "$IN_DIR" -maxdepth 1 -type f -name "chr*_OID*_*_cis.txt" | sort)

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
            print $0, "chr", "OlinkID", "gene", "source_file"
            header_written = 1
        }
        next
    }
    {
        print $0, chr, OlinkID, gene, FILENAME
    }
' "${FILES[@]}" > "$OUT_FILE"

echo "Done. Combined file: $OUT_FILE"
wc -l "$OUT_FILE"

gzip "$OUT_FILE"
