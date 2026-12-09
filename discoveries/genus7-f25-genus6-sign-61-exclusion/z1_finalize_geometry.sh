#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C
while [[ "$(find shards-z1-field1 -name '[0-9]*-[0-9]*.out' | wc -l)" -ne 88 || "$(find shards-z1-field2-pair -name '[0-9]*-[0-9]*.out' | wc -l)" -ne 88 ]]; do sleep 8; done
mkdir -p z1-final-geometry
for p in shards-z1-field1 shards-z1-field2-pair; do
 python3 merge_shards.py "$p" >"z1-final-geometry/$p.coverage"
 grep -q '5601/5601' "z1-final-geometry/$p.coverage"
done
{
 cat shards-z1-field1/*.out | ./canonical_fast >z1-final-geometry/field1.part
 mv z1-final-geometry/field1.part z1-final-geometry/field1.keys
} 2>z1-final-geometry/field1.report & a=$!
{
 cat shards-z1-field2-pair/*.out | ./canonical_fast --alternate >z1-final-geometry/field2.part
 mv z1-final-geometry/field2.part z1-final-geometry/field2.keys
} 2>z1-final-geometry/field2.report & b=$!
wait "$a";wait "$b"
cmp z1-final-geometry/field1.keys z1-final-geometry/field2.keys
(
 cd z1-final-geometry
 sha256sum field{1,2}.keys
 cmp field1.report field2.report
 cat field1.report
) | tee z1-final-geometry/verified.txt
