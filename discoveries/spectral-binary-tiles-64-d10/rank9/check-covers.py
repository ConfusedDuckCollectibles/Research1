"""Regenerate complete cover censuses and positive pair certificates."""
import json
import os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from subprocess import run, PIPE

root = Path("census-67")
root.mkdir(exist_ok=True)
base = Path.cwd()
rows = json.loads(Path("rank9-classes-all.json").read_text())
ids = [i for i,r in enumerate(rows) if any(k.endswith(":0") for k in r["counts"])]
assert len(ids)==36
(root/"classes.json").write_text(json.dumps(rows))

def quotient(K):
    pivots = {}
    for x in K:
        while x:
            j = x.bit_length()-1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    assert len(pivots)==6
    free = [i for i in range(15) if i not in pivots]
    def project(x):
        for i in sorted(pivots, reverse=True):
            if x>>i&1:
                x ^= pivots[i]
        return sum(((x>>i)&1)<<j for j,i in enumerate(free))
    B = [0]+[project(1<<i) for i in range(15)]
    assert len(set(B))==16
    return B

def check(k):
    with (root/f"cover9-{k}.txt").open("w") as out:
        p = run(["./covers9","150000000",*map(str,quotient(rows[k]["K"]))],
                stdout=out,stderr=PIPE,text=True,check=True)
    print(k, p.stderr.strip(), flush=True)
    assert p.stderr.strip().endswith("exhaustive 1")
    assert (root/f"cover9-{k}.txt").stat().st_size>0
    with (root/f"{k}-masks.log").open("w") as f:
        run([base/"masks9-native",str(k)],cwd=root,stderr=f,check=True)
    with (root/f"{k}-cert.txt").open("w") as f, (root/f"{k}-cert.log").open("w") as g:
        run([base/"masks9-check",str(k),"25000"],cwd=root,stdout=f,stderr=g,check=True)

with ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS","4"))) as pool:
    list(pool.map(check,ids))
