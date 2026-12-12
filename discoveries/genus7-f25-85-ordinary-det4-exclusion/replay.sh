#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
mkdir -p genus7-f25-87-exclusion genus7-f25-88-exclusion ord
base=https://raw.githubusercontent.com/ConfusedDuckCollectibles/Research1/1a8beeed32b859eb70a279fd323b46c0da218658/discoveries
get() { curl -fsSL --retry 2 --max-time 45 "$1" -o "$2"; }
get https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim5 dim5.txt &
a=$!
get "$base/genus7-f25-87-exclusion/verify.cpp" genus7-f25-87-exclusion/verify.cpp &
b=$!
get "$base/genus7-f25-88-exclusion/quatern.cpp" genus7-f25-88-exclusion/quatern.cpp &
c=$!
get "$base/genus7-f25-86-four-types/ordprep.py" ordprep.py &
d=$!
surf="$base/genus7-f25-86-ordinary-surface-exclusion"
get "$surf/ord-surface-eval.py" ord-surface-eval.py &
e=$!
get "$surf/ord-surface-scan.cpp" all6.cpp &
f=$!
get "$surf/verify-directional.py" verify-directional.py &
g=$!
for p in "$a" "$b" "$c" "$d" "$e" "$f" "$g"; do wait "$p"; done
printf '%s  %s\n' b6946e99d8ecdca4e6b8dd1f860a53c184e7384682494264fd667af9fca1ffc4 dim5.txt | sha256sum -c
cp "$src/lattice.cpp" ord/mark.cpp
cp "$src/expected-lattices.txt" .
sed -i 's/!=86/!=85/g; s/n==86/n==85/g; s/count 86/count 85/g' all6.cpp
sed -i 's/len(hits)==712/len(hits)==96/;s/len(at)==86/len(at)==85/' verify-directional.py
opt=()
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then opt+=(-mavx2); fi
"${CXX:-g++}" -O3 -std=c++20 ord/mark.cpp -o mark &
a=$!
"${CXX:-g++}" -O3 -std=c++20 "${opt[@]}" all6.cpp -o all6 &
b=$!
python3 ordprep.py 5 dim5.txt > input5
wait "$a"; wait "$b"
./mark 5 6 4 < input5 > first &
a=$!
./mark 5 6 4 reverse < input5 > second &
b=$!
python3 ord-surface-eval.py
export LC_ALL=C
./all6 > forward.hits 2>forward.log &
c=$!
./all6 alternate > reverse.hits 2>reverse.log &
d=$!
wait "$a"; wait "$b"; wait "$c"; wait "$d"
diff -u expected-lattices.txt first
diff -u first second
test "$(grep -c '^3 6:5,5,-1,2 ' first)" = 20
sort forward.hits > primary.hits
sort reverse.hits > secondary.hits
cmp primary.hits secondary.hits
printf '%s  %s\n' 306251bffa67f66bc831986b68551327d9288f5909fd88c8c44b66578ba2b9c4 primary.hits | sha256sum -c
grep -Fqx 'sections 10172526 rational count 85 96 fiber component 0 rational singular 96 no obstruction here 0' forward.log
grep -Fqx 'sections 10172526 rational count 85 96 fiber component 0 rational singular 96 no obstruction here 0' reverse.log
python3 verify-directional.py > directional.log
grep -Fqx 'directional singular certificate: 96 sections; rational singular-point multiplicities [(3, 96)]' directional.log
cat directional.log
echo 'Two ordinary 85-point Weil types excluded.'
