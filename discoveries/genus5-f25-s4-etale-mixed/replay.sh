#!/bin/sh
set -eu
python3 targets.py
for d in 2 3; do python3 scan.py "$d" mixed > "scan$d.txt"; done
c++ -w -std=c++17 -O3 bridge.cpp -o bridge
for d in 2 3; do 
 python3 bridge.py "$d"; ./bridge "$d" > "bridged$d.txt"
done
python3 lowthird_targets.py > lowthird-targets.txt
c++ -w -std=c++17 -O3 lowthird.cpp -o lowthird
for d in 2 3; do ./lowthird "$d" > "lowthird$d.txt"; done
python3 lowfourth_targets.py > lowfourth-targets.txt
c++ -w -std=c++17 -O3 lowfourth.cpp -o lowfourth
for d in 2 3; do ./lowfourth "$d" > "lowfourth$d.txt"; done
for d in 2 3; do python3 sieve.py "lowfourth$d.txt" > "conclusion$d.txt"; done
python3 verify.py
