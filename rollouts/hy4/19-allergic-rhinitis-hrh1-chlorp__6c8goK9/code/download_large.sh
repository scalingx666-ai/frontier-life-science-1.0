#!/bin/sh
set -e
cd /app
mkdir -p data/large
cat > data/large/urls.txt <<'EOF'
https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197289/suppl/GSE197289_snRNA-seq_human_raw_counts.RDS.gz	data/large/GSE197289_human_raw_counts.RDS.gz
https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276892/suppl/GSM6276892_male_1_normalized_expression_matrix.csv.gz	data/large/GSM6276892_male_1_normalized_expression_matrix.csv.gz
https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276895/suppl/GSM6276895_female_2_normalized_expression_matrix.csv.gz	data/large/GSM6276895_female_2_normalized_expression_matrix.csv.gz
https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276896/suppl/GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz	data/large/GSM6276896_10X_ec_ct_normalized_expression_matrix.csv.gz
https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6276nnn/GSM6276897/suppl/GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz	data/large/GSM6276897_10X_ec_ar_normalized_expression_matrix.csv.gz
EOF
while IFS="$(printf '\t')" read -r url path; do
  [ -s "$path" ] && continue
  echo "START $(date -u +%T) $path"
  curl -sSL --retry 4 --retry-delay 3 --max-time 1800 "$url" -o "$path.tmp"
  mv "$path.tmp" "$path"
  echo "DONE $(date -u +%T) $path $(wc -c < "$path")"
done < data/large/urls.txt
