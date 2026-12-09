"""Verify every claim and link each block to its exact input."""
import json, re
from hashlib import sha256
from pathlib import Path
import subprocess

def datahash(path):
    with path.open('rb') as f:
        h=sha256()
        for b in iter(lambda:f.read(1<<20),b''):
            h.update(b)
    return h.hexdigest()

keys = 'a1858d435c58dff7fe9b1b76f03cae13b97a1f788cd16fc39249319e13064d10'
for i in (1,2):
    assert datahash(Path(f'z1-final-geometry/field{i}.keys')) == keys
    assert Path(f'z1-final-geometry/field{i}.report').read_text() == 'raw sections 4248584; smooth sections 4131670; section orbits 1984683\n'
for d in ('shards-z1-field1','shards-z1-field2-pair'):
    res=subprocess.check_output(['python3','merge_shards.py',d],text=True)
    assert res == f'{d}: 5601/5601 normalized B tasks verified, 4248584 raw, 4131670 smooth\n'

totals=dict.fromkeys(('smooth','pass2','match','orbits_in_shard'),0)
seen=set()
for lo in range(0,5601,64):
    hi=min(lo+64,5601)
    stem=f'{lo:04d}-{hi:04d}'
    prof=Path(f'z1-profile-shards/{stem}.json')
    row=json.loads(prof.read_text())
    assert (row['lo'],row['hi'])==(lo,hi)
    for k in totals:
        totals[k]+=row[k]
    coeff=prof.with_suffix('.orbits')
    assert datahash(coeff)==row['canonical_sha256']
    count=0
    for choice in coeff.read_bytes().splitlines():
        section=choice.partition(b'; ')[2]
        assert section and section not in seen
        seen.add(section);count+=1
    assert count==row['orbits_in_shard']
    d=Path(f'z1-direct-shards/{stem}.log')
    assert d.read_text()==f'direct Horner recheck {count} representatives\n'
    ray=json.loads(Path(f'z1-ray-interpolated/{stem}.json').read_text())
    assert (ray['lo'],ray['hi'],ray['orbits'],ray['input_sha256']) == (lo,hi,count,row['canonical_sha256'])
    for tag in 'AB':
        out=Path(f'z1-ray-interpolated/{stem}-{tag}.log')
        s=ray[tag]
        assert datahash(out)==s['sha256']
        assert s['choices']==30*count and not s['surviving_orbits']
        ids=set()
        for line in out.read_text().splitlines():
            i,r,b,v=map(int,re.fullmatch(r'candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank \d+ survivors (\d+)',line).groups())
            assert 0<=i<count and i not in ids and 0<r<=64 and b==30 and v==0
            ids.add(i)
        assert len(ids)==count
assert list(totals.values())==[4131670,1379138,456014,219045] and len(seen)==219045
print(totals)
print('6,571,350 proposed total places, zero survivors, in each schedule.')
