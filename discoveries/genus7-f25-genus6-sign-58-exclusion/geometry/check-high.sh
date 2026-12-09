#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
z="$1"
case "$z" in 8) n=1118;; 10) n=158;; *) exit 2;; esac
bash geometry-verify58.sh "$z" >"geometry-z$z-complete.part"
mv "geometry-z$z-complete.part" "geometry-z$z-complete.log"
python3 merge58.py "z$z-f1" --emit | OMP_NUM_THREADS="${RAY_THREADS:-4}" ./profile58 | LC_ALL=C sort >"z$z-all-profiles.txt"
p="z$z-all-profiles.txt"; test "$(wc -l < "$p")" -eq "$n"
test "$(sort -u "$p" | wc -l)" -eq "$n"
export OMP_NUM_THREADS="${RAY_THREADS:-4}"
./direct58-paired < "$p"
./ray58 4591 64 < "$p" >"z$z-ray-4591.txt"
./ray58 5713 64 < "$p" >"z$z-ray-5713.txt"
./ray58-brute 5713 64 < "$p" >"z$z-cross-brute.txt"
./ray58-mask 5713 64 < "$p" >"z$z-cross-original.txt"
