#!/bin/bash

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/
# Directory containing the files (adjust as needed)
IN_DIR="03-cardia_gmmat_magee/results/time_interaction"
OUT_FILE="03-cardia_gmmat_magee/results/time_interaction/all_cis_results_combined.txt"

rm -f "$OUT_FILE"

FILES=$(find "$IN_DIR" -maxdepth 1 -type f -name "chr*_OID*_*_cis.txt" | sort)

FILE_COUNT=$(echo "$FILES" | wc -l)
echo "Found $FILE_COUNT files to concatenate"

FIRST=1
for f in $FILES; do
    fname=$(basename "$f")

    if [ "$FIRST" -eq 1 ]; then
        awk -v fname="$fname" -v OFS='\t' '
            BEGIN {
                split(fname, parts, "_")
                chr = parts[1]
                OlinkID = parts[2]
                gene = parts[3]
            }
            NR==1 {print $0, "chr", "OlinkID", "gene", "source_file"; next}
            {print $0, chr, OlinkID, gene, fname}
        ' "$f" > "$OUT_FILE"
        FIRST=0
    else
        awk -v fname="$fname" -v OFS='\t' '
            BEGIN {
                split(fname, parts, "_")
                chr = parts[1]
                OlinkID = parts[2]
                gene = parts[3]
            }
            NR==1 {next}
            {print $0, chr, OlinkID, gene, fname}
        ' "$f" >> "$OUT_FILE"
    fi
done


echo "Done. Combined file: $OUT_FILE"
wc -l "$OUT_FILE"

gzip $OUT_FILE 
