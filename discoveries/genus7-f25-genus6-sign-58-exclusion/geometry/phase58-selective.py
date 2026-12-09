"""Checkpointed exact degree-two and -three profiles followed by four lift tests."""
import argparse, collections, fcntl, hashlib, json, os, re, subprocess, time
from pathlib import Path
from orbit import canonical
from checkpoint58 import locate,open_data,hash_data,last_line

ap=argparse.ArgumentParser()
ap.add_argument('z',type=int)
ap.add_argument('--follow',action='store_true')
ap.add_argument('--threads',type=int,default=2)
ap.add_argument('--first-rows',type=int,default=32)
ap.add_argument('--start',type=int,default=0)
ap.add_argument('--stop',type=int,default=5601)
ap.add_argument('--output',type=Path)
ap.add_argument('--input-dir',type=Path)
ap.add_argument('--step',type=int,default=64)
ap.add_argument('--piece-size',type=int,default=640)
ap.add_argument('--canonical-profile',action='store_true')
ap.add_argument('--dual-solver',action='store_true')
ap.add_argument('--reference-binary',default='ray58-original-fast')
ap.add_argument('--direct-binary',default='direct58-fast')
args=ap.parse_args()
z=args.z; assert z in range(0,11,2)
N=(58-z)//2
d=args.input_dir or Path(f'z{z}-f1')
k=Path(f'z{z}-arith')
o=args.output or Path(f'z{z}-phase');o.mkdir(exist_ok=True)
assert 1<=args.first_rows<=64 and 0<=args.start<args.stop<=5601
step=args.step
assert args.piece_size>0
assert step>0 and not args.start%step and (not args.stop%step or args.stop==5601)
assert step==64 or (args.input_dir is not None and args.output is not None)
stems=[f'{a:04d}-{min(a+step,5601):04d}' for a in range(args.start,args.stop,step)]
env={**os.environ,'OMP_NUM_THREADS':str(args.threads)}
scans=[('interpolate-A','ray58',4591),('interpolate-B','ray58',5713),
       ('brute-B','ray58-brute',5713),('reference-B',args.reference_binary,5713)]
for wait in (k/'full.txt',k/'early.txt'):
    while not wait.exists():
        if not args.follow: raise FileNotFoundError(wait)
        time.sleep(2)
def hash_(path):return hashlib.sha256(path.read_bytes()).hexdigest()
keys={tuple(map(int,l.split())) for l in (k/'full.txt').open()}
assert keys and all(x[0]==58 and x[3]==z for x in keys)
globalkey=hash_(k/'full.txt')
profile_recipe=hashlib.sha256((hash_(Path('profile58'))+hash_(k/'early.txt')).encode()).hexdigest()
canonical_recipe=hashlib.sha256((profile_recipe+hash_(Path('precanonical58'))).encode()).hexdigest()
dual_sha=hash_(Path('ray58-double')) if args.dual_solver else None
test_recipe=hashlib.sha256(json.dumps(dict(
    controller=hash_(Path(__file__)), direct=(args.direct_binary,hash_(Path(args.direct_binary))),
    configured_scans=[(tag,bin_name,seed,hash_(Path(bin_name))) for tag,bin_name,seed in scans],
    dual=dual_sha, z=z, cap=args.first_rows, piece_size=args.piece_size),sort_keys=True).encode()).hexdigest()[:20]

def replay(stem):
    p=locate(d,stem)
    finish=o/(stem+'.json')
    if not p.exists() or finish.exists():return
    lock=o/(stem+'.lock')
    with lock.open('a') as f:
        try:fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return
        if finish.exists():return
        build(stem,p,finish)

def build(stem,p,finish):
    lo,hi=map(int,stem.split('-'))
    footer=last_line(p)
    a,b,r,g=map(int,re.fullmatch(r'tasks (\d+) frames (\d+) raw (\d+) smooth (\d+)\n',footer).groups())
    assert a==hi-lo and b>0 and g<=r
    p_hash=hash_data(p)
    piece_dir=o/'.pieces'/stem
    piece_dir.mkdir(parents=True,exist_ok=True)
    manifest=piece_dir/'prepared.json'
    w=o/(stem+'.orbits')
    if manifest.exists():
        prev=json.loads(manifest.read_text())
        assert prev['keys_sha256']==globalkey and prev['input_sha256']==p_hash and prev['profile_recipe'] in (profile_recipe,canonical_recipe)
        assert prev['orbits_sha256']==hash_(w)
        passed,matched=prev['pass2'],prev['match']
        return verify_pieces(stem,finish,lo,hi,r,g,passed,matched,w,p_hash,piece_dir)
    weights=None
    if args.canonical_profile:
        with open_data(p,'rb') as f:
            canon=subprocess.run(['./precanonical58'],input=f.read(),capture_output=True,check=True,env=env).stdout
        weights={}
        for entry in canon.decode().splitlines():
            v,row=entry.split(' ',1)
            assert row.startswith('candidate N 58 A ') and row not in weights
            weights[row]=int(v)
        assert sum(weights.values())==g and all(v>0 for v in weights.values())
        exact=subprocess.run(['./profile58',str(k/'early.txt')],input=chr(10).join(weights)+chr(10),
                             capture_output=True,text=True,env=env,check=True).stdout
    elif p.suffix=='.gz':
        with open_data(p,'rb') as f:
            exact=subprocess.run(['./profile58',str(k/'early.txt')],input=f.read(),capture_output=True,
                                 env=env,check=True).stdout.decode()
    else:
        with p.open() as f:
            exact=subprocess.run(['./profile58',str(k/'early.txt')],stdin=f,capture_output=True,text=True,env=env,check=True).stdout
    rows={}
    passed=matched=0
    for l in exact.splitlines():
        stats,sep,data=l.partition('; ')
        sig=tuple(map(int,stats.split()))
        assert sep and len(sig)==6 and sig[0]==58 and sig[3]==z
        weight=1 if weights is None else weights[data]
        passed+=weight
        if sig not in keys:continue
        matched+=weight
        word=data.split()
        assert word[:4]==['candidate','N','58','A'] and word[10]=='B'
        x=canonical(tuple(map(int,word[4:10]+word[11:])))
        assert rows.setdefault(x,sig)==sig
    assert len(rows)<=matched<=passed<=g
    part=w.with_suffix('.orbitpart')
    part.write_text(''.join(f"{' '.join(map(str,v))} ; candidate N 58 A {' '.join(map(str,x[:6]))} B {' '.join(map(str,x[6:]))}\n"
                         for x,v in sorted(rows.items())))
    part.replace(w)
    payload={'input_sha256':p_hash,'keys_sha256':globalkey,'orbits_sha256':hash_(w),
             'profile_recipe':canonical_recipe if args.canonical_profile else profile_recipe,'pass2':passed,'match':matched,'orbit_count':len(rows)}
    part_manifest=manifest.with_suffix('.part')
    part_manifest.write_text(json.dumps(payload,sort_keys=True)+'\n')
    part_manifest.replace(manifest)
    return verify_pieces(stem,finish,lo,hi,r,g,passed,matched,w,p_hash,piece_dir)

def verify_pieces(stem,finish,lo,hi,r,g,passed,matched,w,p_hash,piece_dir):
    details={}
    chunks=w.read_text().splitlines(keepends=True)
    parse=re.compile(r'candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)')
    def parse_runs(raw,cap,ranges):
        data={}
        for l in raw:
            u,v,b,rank,s=map(int,parse.fullmatch(l).groups())
            assert 0<=u<len(ranges) and ranges[u] not in data and 0<=v<=cap and b==N and 0<=rank<=N and 0<=s<=N
            data[ranges[u]]=(v,b,rank,s)
        assert len(data)==len(ranges)
        return data
    def run(cmd,seed,cap,ranges):
        return subprocess.run(['./'+cmd,str(seed),str(cap)],input=''.join(chunks[j] for j in ranges),
                              stdout=subprocess.PIPE,env=env,text=True,check=True).stdout.splitlines()
    def run_all(cap,ranges):
        if not args.dual_solver:
            return {tag:parse_runs(run(cmd,seed,cap,ranges),cap,ranges) for tag,cmd,seed in scans}
        outcomes={tag:parse_runs(run(cmd,seed,cap,ranges),cap,ranges)
                  for tag,cmd,seed in scans if tag not in ('interpolate-B','brute-B')}
        double=run('ray58-double',5713,cap,ranges)
        assert all(l.startswith('candidate ') or l.startswith('brute candidate ') for l in double)
        outcomes['interpolate-B']=parse_runs((l for l in double if l.startswith('candidate ')),cap,ranges)
        outcomes['brute-B']=parse_runs((l[len('brute '):] for l in double if l.startswith('brute ')),cap,ranges)
        return outcomes
    def update_open(cap,parsed):
        # Relations verified at each smaller cap are already sufficient for
        # that check if it has no surviving weight-two support.
        open_by_tag={tag:sorted(j for j,row in records.items() if row[-1])
                     for tag,records in parsed.items()}
        visits=len(set().union(*open_by_tag.values()))
        for tag,cmd,seed in scans:
            sel=open_by_tag[tag]
            if not sel or (args.dual_solver and tag in ('interpolate-B','brute-B')):continue
            parsed[tag].update(parse_runs(run(cmd,seed,cap,sel),cap,sel))
        if args.dual_solver:
            assert open_by_tag['interpolate-B']==open_by_tag['brute-B']
            sel=open_by_tag['interpolate-B']
            if sel:
                values=run('ray58-double',5713,cap,sel)
                for tag,prefix in (('interpolate-B','candidate '),('brute-B','brute candidate ')):
                    parsed[tag].update(parse_runs((l[6:] if tag=='brute-B' else l for l in values if l.startswith(prefix)),cap,sel))
        return visits, {tag:len(sel) for tag,sel in open_by_tag.items()}
    seen={tag:{} for tag,*_ in scans}
    retried=0
    retried32=0
    recipe=f"{args.piece_size}-{args.first_rows}-{test_recipe}"
    for lo_piece in range(0,len(chunks),args.piece_size):
        hi_piece=min(lo_piece+args.piece_size,len(chunks))
        bounds=range(lo_piece,hi_piece)
        piece=piece_dir/(f"{lo_piece:08}-{hi_piece:08}-{recipe}.json")
        sample=''.join(chunks[j] for j in bounds)
        digest=hashlib.sha256(sample.encode()).hexdigest()
        if piece.exists():
            det=json.loads(piece.read_text())
            assert digest==det['input_sha256'] and det['test_recipe']==test_recipe
            assert det['dual_binary_sha256']==dual_sha
            assert 0<=det['retried64']<=len(bounds) and 0<=det['retried32']<=len(bounds)
            parsed={tag:{int(u):tuple(v) for u,v in records.items()} for tag,records in det['records'].items()}
            assert set(parsed)=={tag for tag,*_ in scans}
            assert all(set(records)==set(bounds) for records in parsed.values())
            retried+=det['retried64']
            retried32+=det.get('retried32',0)
        else:
            direct=subprocess.run(['./'+args.direct_binary],input=sample,capture_output=True,env=env,text=True,check=True).stdout
            assert direct==f'direct Horner recheck {len(bounds)} representatives\n'
            parsed=run_all(args.first_rows,bounds)
            n32, by32=update_open(32,parsed) if args.first_rows<32 else (0,{})
            nretry, by64=update_open(64,parsed) if args.first_rows<64 else (0,{})
            det={'input_sha256':digest,'records':parsed,'retried64':nretry,'retried32':n32,
                 'retried_by_method_32':by32,'retried_by_method_64':by64,
                 'test_recipe':test_recipe,'dual_binary_sha256':dual_sha}
            tmp=piece.with_suffix('.part')
            tmp.write_text(json.dumps(det,sort_keys=True)+'\n')
            tmp.replace(piece)
            retried+=nretry
            retried32+=n32
        for tag,_ in seen.items():seen[tag].update(parsed[tag])
    for tag,data in seen.items():
        assert set(data)==set(range(len(chunks)))
        out=o/f'{stem}-{tag}.log'
        part=out.with_suffix('.part')
        part.write_text(''.join(f'candidate {u} relations {v} branches {b} min-consistent-rank {rank} survivors {s}\n'
                                for u,(v,b,rank,s) in sorted(data.items())))
        part.replace(out)
        details[tag]={'survivors':{u:row[-1] for u,row in data.items() if row[-1]},'hash':hash_(out)}
    assert details['interpolate-B']['survivors']==details['brute-B']['survivors']
    summary={'lo':lo,'hi':hi,'z':z,'raw':r,'smooth':g,'pass2':passed,'match':matched,'orbits_in_shard':len(chunks),'choices':N*len(chunks),
             'first_rows':args.first_rows,'retried32':retried32,'retried64':retried, 'keys_sha256':globalkey,'input_sha256':p_hash,'orbits_sha256':hash_(w),'results':details}
    x=finish.with_suffix('.part')
    x.write_text(json.dumps(summary,sort_keys=True)+'\n')
    x.replace(finish)
    print(stem,g,passed,matched,len(chunks),{x:len(y['survivors']) for x,y in details.items()},flush=True)

while True:
    for stem in stems:replay(stem)
    if all((o/(s+'.json')).exists() for s in stems) or not args.follow:break
    time.sleep(3)
