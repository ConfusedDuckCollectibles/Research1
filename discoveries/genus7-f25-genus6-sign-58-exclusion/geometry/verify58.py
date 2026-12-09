"""Verify an exact 58-point branch, or report only its contiguous progress."""
from pathlib import Path
import sys, hashlib, json, re, subprocess
from checkpoint58 import locate,hash_data
z=int(sys.argv[1]); N=(58-z)//2
root=Path(f'z{z}-phase')
fpath=Path(f'z{z}-f1')
sigs=Path(f'z{z}-arith/full.txt')
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
tags=['interpolate-A','interpolate-B','brute-B','reference-B']
total={k:0 for k in ('raw','smooth','pass2','match','orbits_in_shard','choices')}
survivors={t:0 for t in tags};orbits=set(); end=0
for lo in range(0,5601,64):
    hi=min(lo+64,5601)
    stem=f'{lo:04d}-{hi:04d}'
    p=root/(stem+'.json')
    if not p.exists():break
    j=json.loads(p.read_text())
    assert (j['lo'],j['hi'],j['z'])==(lo,hi,z)
    for k in total:total[k]+=j[k]
    for m in tags:survivors[m]+=sum(j['results'][m]['survivors'].values())
    if '--prefix' not in sys.argv:
        assert H(sigs)==j['keys_sha256'] and hash_data(locate(fpath,stem))==j['input_sha256']
        p2=root/(stem+'.orbits')
        assert H(p2)==j['orbits_sha256']
        records=p2.read_text().splitlines()
        assert len(records)==j['orbits_in_shard'] and j['choices']==len(records)*N
        orbits.update(r.partition('; ')[2] for r in records)
        for m in tags:
            p3=root/f'{stem}-{m}.log'
            assert H(p3)==j['results'][m]['hash']
            got={}; ids=set()
            for line in p3.read_text().splitlines():
                u,c,b,k,s=map(int,re.fullmatch(r'candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)',line).groups())
                assert 0<=u<len(records) and u not in ids and 0<=c<=64 and b==N and 0<=k<=N and 0<=s<=N
                if s:got[str(u)]=s
                ids.add(u)
            assert len(ids)==len(records) and got==j['results'][m]['survivors']
    end=hi
print(z, f'{end}/5601',total,'candidate survivors by method',survivors,flush=True)
if '--prefix' not in sys.argv:
    assert end==5601
    for i in (1,2):
        result=subprocess.check_output(['python3','merge58.py',f'z{z}-f{i}'],text=True)
        print(result.strip())
        assert result==f'z{z}-f{i}: 5601/5601 normalized B tasks verified, {total["raw"]} raw, {total["smooth"]} smooth\n'
    print('Distinct matched canonical sections',len(orbits))
    if any(survivors.values()):raise SystemExit('Nonempty lift frontier; no exclusion.')
