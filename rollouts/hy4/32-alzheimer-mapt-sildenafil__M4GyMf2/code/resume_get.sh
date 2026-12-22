#!/bin/sh
UA="Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36"
url="$1"; out="$2"; i=0
while [ $i -lt 25 ]; do
  before=$(wc -c < "$out")
  code=$(curl -sS -g -A "$UA" -L -C - --max-time 120 -o "$out" -w "%{http_code} %{size_download}" "$url" 2>/dev/null)
  sz=$(wc -c < "$out"); got=${code##* }
  if gzip -t "$out" >/dev/null 2>&1; then echo "OK-GZIP $out $sz (attempt $i)"; exit 0; fi
  tail -c 5000 "$out" | grep -q "Blocked Diagnostic" && { echo "blockpage appended, truncate to $before"; head -c "$before" "$out" > "$out.tmp"; mv "$out.tmp" "$out"; }
  i=$((i+1)); echo "resume $out $i code=$code before=$before now=$(wc -c < "$out")"; sleep 2
done
echo "FAIL $out"; exit 1
