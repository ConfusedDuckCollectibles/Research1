#!/usr/bin/env bash
set -euo pipefail
p=$(mktemp -d)
trap 'rm -rf "$p"' EXIT
source_dir=$(cd -- "$(dirname -- "$0")" && pwd)
cd "$p"
cp "$source_dir"/{sturm50.py,base50.py,baseclasses.py,cover50.py,replaycover50.cpp,cm.js,cm-witness.json,cm_replay.py,biell50.cpp,biell49t8.cpp,biellcheck.py,biell_replay.py,residue49.py,gluing.py} .
python3 sturm50.py | tee sturm50.out
diff -u "$source_dir/sturm50.out" sturm50.out
python3 gluing.py | diff -u "$source_dir/gluing.out" -
python3 residue49.py | diff -u "$source_dir/residue49.out" -
node cm.js
python3 cm_replay.py | diff -u "$source_dir/cm_replay.out" -
python3 baseclasses.py
python3 cover50.py | diff -u "$source_dir/cover50.out" -
c++ -std=c++17 -O3 replaycover50.cpp -o cover
./cover | diff -u "$source_dir/replaycover50.out" -
c++ -std=c++17 -O3 biell50.cpp -o biell50
./biell50 > biell50.tsv
python3 biellcheck.py | diff -u "$source_dir/biellcheck.out" -
c++ -std=c++17 -O3 biell49t8.cpp -o biell49t8
./biell49t8 > biell49t8.tsv
test ! -s biell49t8.tsv
python3 biell_replay.py | diff -u "$source_dir/biell_replay.out" -
echo "All exact checks matched."
