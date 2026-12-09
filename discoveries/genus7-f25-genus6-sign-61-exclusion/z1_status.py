"""Read summary checkpoints and verify their ranges, counts, and payload hashes."""
import hashlib,json,re
from pathlib import Path
r=Path(__file__).resolve().parent
def scan(d):
    paths=sorted(p for p in d.glob('*.json') if re.fullmatch(r'\d{4}-\d{4}\.json',p.name))
    end=0;rows=[]
    for p in paths:
        a=json.loads(p.read_text())
        lo,hi=map(int,p.stem.split('-'))
        if lo!=end:break
        assert lo==end==a['lo'] and lo<hi==a['hi'] and hi<=5601
        rows.append(a);end=hi
    return end,rows
p=r/'z1-profile-shards'
end,q=scan(p)
print(f"Profiles: {end}/5601 normalized B tasks; " +
      ", ".join(f"{k}={sum(a[k] for a in q)}" for k in ('smooth','pass2','match','orbits_in_shard')))
for d in (r/'z1-ray-shards',r/'z1-ray-interpolated'):
    end,a=scan(d)
    for i,x in enumerate(a):
        assert x['input_sha256']==q[i]['canonical_sha256']
        assert x['orbits']==q[i]['orbits_in_shard']
        for s in 'AB':
            assert x[s]['choices']==30*x['orbits']
    print(f"{d.name}: {end}/5601 normalized B tasks; " +
          f"{sum(x['orbits'] for x in a)} orbit records; " +
          ", ".join(f"{s}: {sum(x[s]['choices'] for x in a)} choices/{sum(len(x[s]['surviving_orbits']) for x in a)} surviving orbit records" for s in 'AB'))
if '--check-unique' in __import__('sys').argv:
    seen=set()
    for i,x in enumerate(q):
        s=(p/(f"{x['lo']:04d}-{x['hi']:04d}.orbits")).read_bytes()
        assert hashlib.sha256(s).hexdigest()==x['canonical_sha256']
        for row in s.splitlines():
            coeff=row.partition(b'; ')[2]
            assert coeff not in seen,coeff
            seen.add(coeff)
    print(f"Global distinct canonical coefficient representatives so far: {len(seen)}")
