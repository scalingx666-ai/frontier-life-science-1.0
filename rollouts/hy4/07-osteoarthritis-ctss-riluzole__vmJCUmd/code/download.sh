set -e
cd /app/data
BASE=https://ftp.ncbi.nlm.nih.gov/geo/series
fetch() {
  url="$BASE/$1/suppl/$2"
  for i in 1 2 3 4 5; do
    if curl -L --retry 5 --retry-all-errors --retry-delay 2 -C - --max-time 900 -sS -O "$url"; then
      expected=$(curl -L --max-time 20 -sSI "$url" | awk 'tolower($1)=="content-length:"{x=$2} END{gsub("\r","",x);print x}')
      actual=$(wc -c < "$2")
      if [ -z "$expected" ] || [ "$actual" = "$expected" ]; then echo "OK $2 $actual expected $expected"; return; fi
      echo "RETRY incomplete $2 actual $actual expected $expected"
    fi
  done
  echo "FAIL $2"; return 1
}
fetch GSE104nnn/GSE104782 GSE104782_allcells_UMI_count.txt.gz
fetch GSE104nnn/GSE104782 GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx
fetch GSE255nnn/GSE255460 GSE255460_metadata.csv.gz
fetch GSE255nnn/GSE255460 GSE255460_sc_counts.txt.tar.gz
fetch GSE324nnn/GSE324993 GSE324993_cell_annotation.txt.gz
fetch GSE324nnn/GSE324993 GSE324993_sample_metadata.txt.gz
