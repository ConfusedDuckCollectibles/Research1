#!/usr/bin/env bash
set -euo pipefail
source_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
work_dir="${1:-"$source_dir/work"}"
mkdir -p "$work_dir"
cd "$work_dir"
if [ ! -f perfect15.direct ]; then
    curl -fL --retry 2 'https://arxiv.org/src/0806.2513v3/anc/perfect15' -o perfect15.direct.tmp
    mv perfect15.direct.tmp perfect15.direct
fi
printf '%s  %s\n' 3bcb77324a7770c44f64b785d67d8da0f003113451575e06ca24852c7e5084f3 perfect15.direct | sha256sum -c
CXX="${CXX:-g++}"
for x in kernels-all universal16 all-quotients-cert; do
    "$CXX" -std=c++17 -O3 "$source_dir/$x.cpp" -o "$x"
done
./kernels-all > kernels-direct-all.txt
./kernels-all walsh > kernels-walsh-all.txt
cmp kernels-direct-all.txt kernels-walsh-all.txt
./universal16 > universal16.txt
python3 "$source_dir/universal16-verify.py"
awk '$2>=5' kernels-direct-all.txt > kernels-direct.txt
awk '$2>=5' kernels-walsh-all.txt > kernels-walsh.txt
python3 "$source_dir/all-quotients-input.py" > all-quotients-input.txt
./all-quotients-cert > all-quotients-cert.txt
python3 "$source_dir/all-quotients-verify.py"
sha256sum -c "$source_dir/certificates.sha256"
