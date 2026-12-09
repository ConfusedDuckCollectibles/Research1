#!/usr/bin/env bash
# Rebuild in a durable work directory and resume completed checkpoints.
set -euo pipefail
export LC_ALL=C
here="$(cd "$(dirname "$0")" && pwd)"
mode="${1:-full}"
[[ "$mode" == full || "$mode" == smoke ]]
work="${REPLAY_DIR:-$here/replay-$mode}"
mkdir -p "$work"
cp "$here"/{*.py,*.cpp,*.hpp,shard.sh,z1_finalize_geometry.sh,z1_direct_shards.sh} "$work/"
cd "$work"
threads="${OMP_NUM_THREADS:-4}"
cc() { "${CXX:-c++}" -O3 -fopenmp -std=c++20 "$@"; }
mkdir -p p1 p3 z1-arithmetic
for f in canonical_fast profile_orbit ray-interpolate enumerate_fast; do cc "$f.cpp" -o "$f"; done
cc direct.cpp -o p1/direct
if [[ ! -s p3/formal-fast-1.out ]]; then
 ./enumerate_fast 25 >p3/real.part
 grep -qx "933fcfe0643c830eb641d8ebac0500ceaf3da2486dad488471eaaf3165f8adc3  p3/real.part" <(sha256sum p3/real.part)
 python3 screen.py p3/real.part 1 >p3/formal.part
 mv p3/formal.part p3/formal-fast-1.out
fi
printf '%s  %s\n' 046bc790d333ed2f30aaebd1009fb27fa6772f7e753e0c8f1a961d885b6942de p3/formal-fast-1.out | sha256sum -c
(cd z1-arithmetic; python3 ../match-fast.py ../p3/formal-fast-1.out)
if [[ "$mode" == smoke ]]; then stop=8; else stop=5601; fi
bash shard.sh 1 1 "$threads" 0 "$stop" 64
SCAN_VARIANT=pair bash shard.sh 1 2 "$threads" 0 "$stop" 64
if [[ "$mode" == full ]]; then bash z1_finalize_geometry.sh; fi
PROFILE_THREADS="$threads" python3 z1_prepare.py
RAY_THREADS="$threads" python3 z1_exclude.py
if [[ "$mode" == full ]]; then
 DIRECT_THREADS="$threads" bash z1_direct_shards.sh
 python3 verify.py
else
 f=z1-profile-shards/0000-0008.orbits
 OMP_NUM_THREADS="$threads" ./p1/direct <"$f" | grep -Fx "direct Horner recheck $(wc -l <"$f") representatives"
 python3 z1_status.py --check-unique
fi
