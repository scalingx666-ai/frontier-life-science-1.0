#!/bin/sh
set -e
G=/app/data/GSE135893_matrix.mtx.gz
T=/app/analysis/tables
ROWS=$(cat /app/analysis/sc_gene_rows.txt)
zcat "$G" | awk -v rows="$ROWS" '
 BEGIN{n=split(rows,a,","); for(i=1;i<=n;i++) want[a[i]]=1}
 /^%/ {next}
 NF==3 && $1 ~ /^[0-9]+$/ {tot[$2]+=$3; if($1 in want) print $1,$2,$3 > "/app/analysis/tables/sc_selected.txt"}
 END {for(j in tot) print j,tot[j] > "/app/analysis/tables/sc_totals.txt"}
'
head -3 "$G" > /dev/null
echo "selected lines: $(wc -l < $T/sc_selected.txt)"; echo "cells with totals: $(wc -l < $T/sc_totals.txt)"
