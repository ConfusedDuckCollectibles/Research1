#!/bin/sh
set -eu
python3 defect8.py 8 > defect8.out
python3 global88.py
python3 init.py
python3 validate.py
g++ -O3 -std=c++20 verify.cpp -o verify
./verify
python3 split44-base.py
python3 split44-gen.py
g++ -O3 -std=c++20 -fopenmp split44-independent.cpp -o check44
OMP_NUM_THREADS=4 ./check44
python3 split44-gen-alt.py
g++ -O3 -std=c++20 -fopenmp split44-independent-alt.cpp -o check44alt
OMP_NUM_THREADS=4 ./check44alt
