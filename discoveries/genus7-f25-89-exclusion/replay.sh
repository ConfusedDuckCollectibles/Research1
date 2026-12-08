#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
url=https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19
curl -fLsS "$url/dim7.gz" -o forms.gz
curl -fLsS "$url/dim3" -o dim3
sha256sum -c <<'SUMS'
b6a2b6f07b8fe8184e08783fa2032225b3cb6c56b63009496395a6729070e075  forms.gz
ca9d97d4b94cfc1c6b8978d8de13d74b89bc2c40a2fff46a858cb217a6004455  dim3
SUMS
python3 prepare.py > classes.dat
c++ -O3 -std=c++17 screen.cpp -o screen
./screen < classes.dat > witness.tsv
python3 exact_witness.py
c++ -O3 -std=c++17 sections.cpp -o sections
./sections | tee actual-sections.out
diff -u sections.out actual-sections.out
# Independent finite-field, basis-order and linear-algebra implementation:
python3 divisor.py 6
python3 divisor.py 7
python3 genus3.py
