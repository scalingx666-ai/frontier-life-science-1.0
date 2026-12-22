#!/bin/sh
UA="Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/120 Safari/537.36"
url="$1"; out="$2"; i=0
while [ $i -lt 10 ]; do
  curl -sS -g -A "$UA" -L --max-time 45 -o "$out.tmp" "$url" >/dev/null 2>&1
  sz=$(wc -c < "$out.tmp")
  if [ "$sz" -gt 5000 ] && ! head -c 4000 "$out.tmp" | grep -q "Blocked Diagnostic"; then mv "$out.tmp" "$out"; echo "OK $out $sz"; exit 0; fi
  i=$((i+1)); echo "retry $out $i ($sz)"; sleep 2
done
echo "FAIL $out"; exit 1
