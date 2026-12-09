"""Cross-check published-shape summary, final records, and atomic piece proofs."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re

p=argparse.ArgumentParser()
p.add_argument('z',type=int,choices=[0,2,4,6,8,10])
p.add_argument('--last',type=int,default=4)
p.add_argument('--root',type=Path)
a=p.parse_args()
root=a.root or Path(f'z{a.z}-phase')
tags=('interpolate-A','interpolate-B','brute-B','reference-B')
n=(58-a.z)//2
files=sorted(root.glob('[0-9][0-9][0-9][0-9]-[0-9][0-9][0-9][0-9].json'))
assert files
totals=defaultdict(int)
parser=re.compile(r'candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)')
for p in files[-a.last:] if a.last else files:
    stem=p.stem
    j=json.loads(p.read_text()); assert j['z']==a.z
    assert (j['lo'],j['hi'])==tuple(map(int,stem.split('-')))
    rows=(root/(stem+'.orbits')).read_bytes()
    assert sha256(rows).hexdigest()==j['orbits_sha256']
    rows=rows.splitlines(keepends=True); assert len(rows)==j['orbits_in_shard'] and j['choices']==n*len(rows)
    proofs={}
    for tag in tags:
        b=(root/(stem+'-'+tag+'.log')).read_bytes()
        assert sha256(b).hexdigest()==j['results'][tag]['hash']
        view={}
        for i,row in enumerate(b.decode().splitlines()):
            key, nr, branches, rank, remain=map(int,parser.fullmatch(row).groups())
            assert key==i and branches==n and 0<=nr<=64 and 0<=rank<=n and 0<=remain<=n
            view[i]=(nr,branches,rank,remain)
        assert len(view)==len(rows)
        assert {str(i):row[-1] for i,row in view.items() if row[-1]}==j['results'][tag]['survivors']
        proofs[tag]=view
    assert all(proofs['interpolate-B'][i][-1]==proofs['brute-B'][i][-1] for i in range(len(rows)))
    pieces=root/'.pieces'/stem
    manifest=json.loads((pieces/'prepared.json').read_text())
    for k in ('input_sha256','keys_sha256','orbits_sha256','pass2','match'):
        assert manifest[k]==j[k]
    assert manifest['orbit_count']==len(rows)
    covered=set()
    for q in sorted(pieces.glob('[0-9]*.json')):
        start, stop=map(int,q.stem.split('-')[:2])
        if not 0<=start<stop<=len(rows):continue
        d=json.loads(q.read_text()); assert set(d['records'])==set(tags)
        assert d['input_sha256']==sha256(b''.join(rows[start:stop])).hexdigest()
        for tag in tags:
            assert sorted(map(int,d['records'][tag]))==list(range(start,stop))
        # Interrupted runs can leave earlier recipe pieces in the folder. An
        # old piece doesn't corroborate final records unless all methods agree.
        if not all(tuple(d['records'][tag][str(i)])==proofs[tag][i]
                   for tag in tags for i in range(start,stop)):
            totals['old_recipe_pieces']+=1
            continue
        covered.update(range(start,stop)); totals['matching_pieces']+=1
        if 'retried_by_method_32' in d:
            totals['cap32_any']+=d['retried32']
            totals['cap32_method_calls']+=sum(d['retried_by_method_32'].values())
            totals['cap64_any']+=d['retried64']
            totals['cap64_method_calls']+=sum(d['retried_by_method_64'].values())
    assert covered==set(range(len(rows))), (stem,len(rows),len(covered))
    totals['shards']+=1;totals['candidate_sections']+=len(rows);totals['proposed_places_per_method']+=j['choices']
print(a.z,dict(totals))
