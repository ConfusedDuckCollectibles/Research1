#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
g++ -std=c++20 -O3 census.cpp -o census
g++ -std=c++20 -O3 -fopenmp exhaustive.cpp -o exhaustive
g++ -std=c++20 -O3 -fopenmp verify_all.cpp -o verify_all
./census 15000000 >census-reps.txt 2>census.log
grep 'census nodes 59648 leaves 12096 support masks 1788 complete 1' census.log
python3 prepare.py
python3 census_replay.py
./exhaustive >exhaustive.out 2>exhaustive.log
grep -x 'triple charts 4833456 tested quartets 2929074336 no linear 0' exhaustive.out
./verify_all >verify-all.out 2>verify-all.log
grep -x 'triple charts 5846720 tested quartets 1175190720 no linear 0' verify-all.out
