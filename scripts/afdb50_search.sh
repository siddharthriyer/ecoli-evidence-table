#!/bin/bash
# Search the 31 no-hit dark proteins against AlphaFold/UniProt50 (+Swiss-Prot, CATH50)
# via the Foldseek web server (search.foldseek.com). Local AFDB50 is ~500GB, so this
# uses the public API instead.
set -u
cd "$(dirname "$0")/.."
OUT=afdb50
mkdir -p "$OUT" "$OUT/raw"
GENES="arpB cysX gfcA mbiA mokB renD yabP yahH yahL yahM ybbV ybjH yceQ ychS yddJ ydjO yffN yffP yffQ yffR yfjH yfjW ygeF ygeI ygeP yjbL yjgW ykgL yqeK ytfI"
for g in $GENES; do
  f=$(ls af_models/${g}_*.pdb 2>/dev/null | head -1)
  [ -z "$f" ] && { echo "SKIP $g (no model)"; continue; }
  [ -s "$OUT/${g}.m8" ] && { echo "HAVE $g"; continue; }
  ID=$(curl -s --max-time 120 -X POST https://search.foldseek.com/api/ticket \
        -F q=@"$f" -F 'mode=3diaa' \
        -F 'database[]=afdb50' -F 'database[]=afdb_swissprot' -F 'database[]=cath50' \
        | python3 -I -c 'import json,sys; print(json.load(sys.stdin).get("id",""))' 2>/dev/null)
  [ -z "$ID" ] && { echo "FAIL-SUBMIT $g"; sleep 60; continue; }
  ST=""
  for i in $(seq 1 60); do
    sleep 10
    ST=$(curl -s --max-time 30 "https://search.foldseek.com/api/ticket/$ID" \
         | python3 -I -c 'import json,sys; print(json.load(sys.stdin).get("status",""))' 2>/dev/null)
    [ "$ST" = "COMPLETE" ] && break
    [ "$ST" = "ERROR" ] && break
  done
  if [ "$ST" != "COMPLETE" ]; then echo "FAIL-$ST $g $ID"; sleep 60; continue; fi
  curl -s --max-time 180 "https://search.foldseek.com/api/result/download/$ID" -o "$OUT/raw/${g}.tar.gz"
  rm -rf "$OUT/raw/$g"; mkdir -p "$OUT/raw/$g"
  tar xzf "$OUT/raw/${g}.tar.gz" -C "$OUT/raw/$g" 2>/dev/null
  # keep identity/score/coverage/taxonomy columns; drop coordinates and alignments
  for m in "$OUT/raw/$g"/alis_*.m8; do
    case "$m" in *_report.m8) continue;; esac
    db=$(basename "$m" .m8); db=${db#alis_}
    awk -v G="$g" -v D="$db" -F'\t' 'BEGIN{OFS="\t"}
      {print G,D,$2,$3,$4,$7,$8,$9,$10,$11,$12,$13,$14,$15,$(NF-1),$NF}' "$m"
  done > "$OUT/${g}.m8"
  n=$(wc -l < "$OUT/${g}.m8")
  echo "OK $g $n hits"
  sleep 20
  rm -f "$OUT/raw/${g}.tar.gz"
done
echo "DONE"
