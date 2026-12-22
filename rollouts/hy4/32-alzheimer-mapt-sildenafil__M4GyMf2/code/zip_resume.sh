#!/bin/sh
UA="Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36"
url="$1"; out="$2"; exp="$3"; i=0
while [ $i -lt 20 ]; do
  before=$(wc -c < "$out")
  curl -sS -g -A "$UA" -L -C - --max-time 90 -o "$out" "$url" >/dev/null 2>&1
  sz=$(wc -c < "$out")
  if [ "$sz" -eq "$exp" ] && python3 -c "import zipfile,sys; zipfile.ZipFile('$out')" 2>/dev/null; then echo "OK-ZIP $out $sz"; exit 0; fi
  tail -c 5000 "$out" | grep -q "Blocked Diagnostic" && { head -c "$before" "$out" > "$out.t"; mv "$out.t" "$out"; }
  i=$((i+1)); echo "resume $out $i $sz/$exp"; sleep 2
done
exit 1
