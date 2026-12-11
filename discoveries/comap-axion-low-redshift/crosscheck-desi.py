"""Compare the local catalogue counts with the separate server-side SQL grouping."""
import csv
import math
from collections import Counter

for i, (r, d) in enumerate([(25.435, 0), (170, 52.5), (226, 55)], 1):
    n = Counter()
    for a in csv.DictReader(open(f"desi-{i}.csv", newline="")):
        x, y, z = (float(a[k]) for k in ("mean_fiber_ra", "mean_fiber_dec", "z"))
        if abs((x-r)*math.cos(math.radians(d))) <= 1 and abs(y-d) <= 1 and 26 <= 39.4/(1+z) <= 34:
            n[a["zcat_primary"], a["program"]] += 1
    expected = {(a["zcat_primary"], a["program"]): int(a["n"])
                for a in csv.DictReader(open(f"direct-{i}.csv", newline=""))}
    assert n == expected
    print(i, "DESI local and SQL agree:", sum(v for (p, s), v in n.items() if p == "t"))
