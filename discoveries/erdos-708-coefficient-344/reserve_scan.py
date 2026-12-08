"""Test stricter receiver capacity; cell sums use exact rational arithmetic."""
from screen import setup
import check_six_prefix as s
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction as Q
import sys
def one(arg):
    c,K,i=arg
    H=setup(c,K)
    if '--fused' in sys.argv:
        import prefix_wheel,prefix_carry
        prefix_wheel.install(s);prefix_carry.install(s)
    a,b=max(s.RECEIVER[0],Q(i,100)),min(s.RECEIVER[1],Q(i+1,100))
    assert a<b and a>(7-c)/7
    # An exact result choosing less than the original regular capacity yields
    # additional reserve on this interval. We make no numerical-fit claims.
    for phi in map(Q,['21/25','22/25','9/10','19/20']):
        try:
            cost,moved=s.cell(a,b,16,fraction=phi,route=False,seven_floor=True)
        except (AssertionError,ValueError):
            continue
        if cost<phi and not moved:
            reserve=(b-a)*(1-phi)
            if '--fused' in sys.argv and a==Q(i,100) and b==Q(i+1,100):
                from pathlib import Path
                import json
                d=Path(f'checkpoints-{c.numerator}-{c.denominator}-{K}-reserve-fused')
                d.mkdir(exist_ok=True)
                (d/f'{i:03}.json').write_text(json.dumps(dict(c=str(c),cutoff=K,H=str(H),lo=i,hi=i+1,
                                                            C='0',R=str(reserve),n=1)))
            return i,str(a),str(b),str(phi),str(reserve),float(cost)
    return i,'no quick certificate'
if __name__=='__main__':
 c=Q(sys.argv[1]);K=int(sys.argv[2])
 inds=list(map(int,sys.argv[3].split(',')))
 with ProcessPoolExecutor(max_workers=2) as p:
    for f in as_completed([p.submit(one,(c,K,i)) for i in inds]):
        print(*f.result(),flush=True)
