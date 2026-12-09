#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
f="$1";threads="$2";start="$3";stop="$4";step="$5";dst="$6"
case "$f" in
 1) source=high58-two.cpp; opts=(-DNS=2 -DAUX=5);;
 2) source=high58-pairs-two.cpp; opts=(-DNS=3 -DREVERSE -DAUX=6);;
 *) exit 2;;
esac
if [[ "$f" = 2 && "${TIGHT_TWO:-0}" = 1 ]]; then
 source=high58-pairs-two-tight.cpp
fi
d="$dst/two-f$f"; mkdir -p "$d"
exec 8>"$d/.scan.lock"
flock -n 8 || { echo "Already running field $f"; exit 4; }
echo "Field $f using $source, ranks $start to $stop"
g++ -std=c++20 -O3 -fopenmp -DMAXBAD=7 -DMINBAD=6 "$source" -o "$d/high" "${opts[@]}"
for ((lo=start;lo<stop;lo+=step)); do
 hi=$((lo+step)); if ((hi>stop));then hi="$stop";fi
 s="$(printf '%04d-%04d' "$lo" "$hi")"
 if [[ ( -s "$dst/z0-f$f/$s.out" || -s "$dst/z0-f$f/$s.out.gz" ) &&
       ( -s "$dst/z2-f$f/$s.out" || -s "$dst/z2-f$f/$s.out.gz" ) ]];then
   rm -f "$d/$s.out" "$d/$s.part"
   continue
 fi
 if [[ ! -s "$d/$s.out" ]];then
   OMP_NUM_THREADS="$threads" "$d/high" "$lo" "$hi" >"$d/$s.part"
   mv "$d/$s.part" "$d/$s.out"
 fi
 python3 split-two58.py "$d/$s.out" "$f" "$lo" "$hi" --directory "$dst" --gzip
 echo "$d/$s";tail -n2 "$d/$s.out"
 rm -f "$d/$s.out"
done
