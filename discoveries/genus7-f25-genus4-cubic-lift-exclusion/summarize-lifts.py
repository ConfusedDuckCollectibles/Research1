"""Summarize lows/highs; fail closed unless every input is covered and rejected."""
from collections import Counter, defaultdict
from pathlib import Path
from math import comb
import re
import sys

atlas = dict()
for i in range(3):
    for line in Path(f"sign{i}.out").read_text().splitlines():
        a,b,c,s,n1,n2,n3,z1,z2,z3 = map(int,line.split())
        key = (a,b,c)
        assert key not in atlas and a == i
        atlas[key] = (n1, (n1-z1)//2)
assert Counter(n for n,_ in atlas.values()) == {50:29556,53:6912,56:792,59:18}
got = set()
counts = defaultdict(Counter)

for name in sys.argv[1:]:
    for line in Path(name).read_text().splitlines():
        if line.startswith("cubic "):
            parts = re.fullmatch(
                r"cubic (\d+) hit3 (\d+) min (\d+); (\d+) (\d+) (\d+) N (\d+) (\d+) rank (\d+) solved (\d+) hit (\d+) hist(?: (\d+):(\d+))?",
                line)
            assert parts, line
            c, h3, minimum, a, b, d, n, rows, rank, solved, hit = map(int, parts.groups()[:11])
            key = (a,b,d)
            n0, rational = atlas[key]
            assert n == n0 and n in (56,59) and rank == rational
            triples = comb(rational,3)
            assert n == 56 or (solved == triples and parts[12] == str(rational-3) and parts[13] == str(triples))
            assert h3 == hit == 0 and minimum > (n-50)//3
            counts[n]["rational_orientations"] += 4*triples
        else:
            a,b,d,n,c,h3 = map(int,line.split())
            key = (a,b,d)
            assert atlas[key][0] == n and n in (50,53) and h3 == 0
        assert key not in got
        got.add(key)
        counts[n]["normalized_sections"] += 1
        counts[n]["split_degree_three_places"] += c
assert got == set(atlas)
print("N1_D,sections,split_degree_three_places,rational_branch_orientations,survivors")
for n in sorted(counts):
    c = counts[n]
    print(n,c["normalized_sections"],c["split_degree_three_places"],c["rational_orientations"],0,sep=",")
