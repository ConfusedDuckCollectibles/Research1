"""Summarize the 58-point case without confusing completed branches with prefixes."""
from pathlib import Path
import ast, hashlib, json, re, subprocess, sys
tags=('interpolate-A','interpolate-B','brute-B','reference-B')
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def covers(seq,z,n):
    p=Path(seq)
    pat=r'candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)'
    seen=set()
    for l in p.read_text().splitlines():
        ix,rows,b,rank,s=map(int,re.fullmatch(pat,l).groups())
        assert 0<=ix<n and ix not in seen and 0<=rows<=64 and b==(58-z)//2 and 0<=rank<=b and s==0
        seen.add(ix)
    assert len(seen)==n
    return digest(p)
def high(z,n):
    paths=(f'z{z}-ray-4591.txt',f'z{z}-ray-5713.txt',f'z{z}-cross-brute.txt',f'z{z}-cross-original.txt')
    proof={tag:covers(path,z,n) for tag,path in zip(tags,paths)}
    k1,k2=Path(f'z{z}-f1.keys'),Path(f'z{z}-f2.keys')
    assert digest(k1)==digest(k2)
    return dict(complete=True,sections=n,places_each=n*((58-z)//2),keys_sha256=digest(k1),proof=proof)
def phase(z):
    p=Path(f'phase-z{z}-complete.log')
    q=Path(f'geometry-z{z}-complete.log')
    domain=f'phase z={z}'
    if not p.is_file() or not q.is_file():
        raw=subprocess.check_output([sys.executable,'verify58.py',str(z),'--prefix'],text=True).strip()
        return dict(complete=False,prefix=raw)
    l=p.read_text().splitlines()
    r=re.fullmatch(fr'{z} 5601/5601 (.*) candidate survivors by method (.*)',l[0])
    assert r is not None, domain
    count,alive=map(ast.literal_eval,r.groups())
    assert set(alive)==set(tags) and not any(alive.values())
    a={(i+1):Path(f'z{z}-f{i+1}.keys'+('.gz' if z in (0,2) else '')) for i in range(2)}
    assert digest(a[1])==digest(a[2])
    assert re.search(fr'raw sections {count["raw"]}; smooth sections {count["smooth"]}; section orbits \d+',q.read_text())
    assert count['choices']==count['orbits_in_shard']*((58-z)//2)
    assert {l[1],l[2]}=={f'z{z}-f{f}: 5601/5601 normalized B tasks verified, {count["raw"]} raw, {count["smooth"]} smooth' for f in (1,2)}
    return dict(complete=True,**count,phase_sha256=digest(p),geometry_sha256=digest(q),keys_wire_sha256=digest(a[1]))
out={10:high(10,158),8:high(8,1118),6:phase(6),4:phase(4),2:phase(2),0:phase(0)}
print(json.dumps(out,indent=2,sort_keys=True))
closed=all(x['complete'] for x in out.values())
print('Entire 58-point sign-cover case complete:',closed)
if '--require-complete' in sys.argv and not closed:sys.exit(1)
