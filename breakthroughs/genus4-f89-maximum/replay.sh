#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$(nproc)}"
python data89.py
python symmetry89.py
python elliptic_check.py
python countorbits.py sym00.txt sym01.txt sym20.txt sym21.txt
python chart_counts.py sym00.txt sym01.txt sym20.txt sym21.txt
python verify89.py
g++ -O3 -std=c++20 root_table_check.cpp -o root-table-check
./root-table-check
# The optional x86-64 AVX-512 implementation uses the same exact cubic table.
# For a portable replay compile scan89-sym.cpp instead.
src=scan89-sym.cpp
if grep -qw avx512f /proc/cpuinfo 2>/dev/null;then src=scan89-vector.cpp;fi
g++ -O3 -march=native -std=c++20 -fopenmp "$src" -o run-scan
mkdir -p replay-results
for ab in 00 20 01 21; do
   a=$(echo "$ab"|cut -c1);b=$(echo "$ab"|cut -c2)
   for ((i=0;i<8012;i+=1000)); do
      j=$((i+1000))
      if [ "$j" -gt 8012 ];then j=8012;fi
      ./run-scan "$a" "$b" "$i" "$j" | tee "replay-results/$ab-$i.log"
   done
done
python check_completed.py replay-results --strict
