#!/bin/sh
UA="Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36"
get(){ url="$1"; out="$2"; curl -sS -g -A "$UA" -L --retry 3 --retry-delay 2 -o "$out" "$url"; echo "$(wc -c < "$out") $out"; sleep 0.6; }
B=https://ftp.ncbi.nlm.nih.gov/geo/series
get "$B/GSE254nnn/GSE254742/suppl/GSE254742_raw_counts.xlsx" GSE254742_raw_counts.xlsx
get "$B/GSE254nnn/GSE254742/matrix/GSE254742_series_matrix.txt.gz" GSE254742_series_matrix.txt.gz
get "$B/GSE131nnn/GSE131617/suppl/GSE131617_Subject_info_Miyashita_TranslPsychiatry_2014_Supple_TS8.xlsx" GSE131617_subject_info.xlsx
get "$B/GSE131nnn/GSE131617/matrix/GSE131617-GPL5175_series_matrix.txt.gz" GSE131617_GPL5175_matrix.gz
get "$B/GSE131nnn/GSE131617/matrix/GSE131617-GPL5188_series_matrix.txt.gz" GSE131617_GPL5188_matrix.gz
get "$B/GSE129nnn/GSE129308/matrix/GSE129308_series_matrix.txt.gz" GSE129308_matrix.gz
get "$B/GSE129nnn/GSE129308/suppl/GSE129308_Sequencing_metrics.csv.gz" GSE129308_metrics.gz
get "$B/GSE5nnn/GSE5281/matrix/GSE5281_series_matrix.txt.gz" GSE5281_matrix.gz
get "$B/GSE5nnn/GSE5281/suppl/GSE5281_sample_characteristics.xls" GSE5281_chars.xls
get "$B/GSE13nnn/GSE13214/soft/GSE13214_family.soft.gz" GSE13214_family.soft.gz
get "$B/GSE13nnn/GSE13214/miniml/GSE13214_family.xml.tgz" GSE13214_family.xml.tgz
get "$B/GSE327nnn/GSE327021/suppl/GSE327021_raw_counts.txt.gz" GSE327021_counts.gz
get "$B/GSE317nnn/GSE317746/soft/GSE317746_family.soft.gz" GSE317746_family.soft.gz
