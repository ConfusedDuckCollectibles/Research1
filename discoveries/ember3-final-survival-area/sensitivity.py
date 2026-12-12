from bisect import bisect_right
from math import sqrt
from audit import int_segments, load
import sys

RISK=((138,121,110,89,71,57,42,24,11,0),(118,102,88,66,53,41,20,11,5,0))

def jumps(c):
    steps=[]
    for (a,p),(b,q) in zip(c,c[1:]):
        if abs(p-q)>0.001:
            assert abs(a-b)<0.005 and p>q>0
            steps.append((a,p,q))
    return steps

def var_bounds(c, i,h, dt=.15, ds=.001):
    rr=RISK[i]
    total=int_segments(c,h)
    lo=hi=0.
    for t,p,q in jumps(c):
        if t-dt>=h: break
        prev=rr[max(0,int((t-dt)//6))]
        later=rr[min(9,1+int((t+dt)//6))]
        assert 0<later<=prev
        # d/[Y(Y-d)] = (S_before/S_after - 1) / Y
        lo+=max(0,total-int_segments(c,min(t+dt,h))-ds*h)**2 * max(0,(p-ds)/(q+ds)-1)/prev
        hi+=(total-int_segments(c,t-dt)+ds*h)**2 * ((p+ds)/(q-ds)-1)/later
    return lo,hi

def incomplete_bounds(c,i,h,dt=.15):
    rr=RISK[i]
    assert h%6==0
    steps=jumps(c); last=int(h//6)
    # The risk-count decreases identify everyone's last known alive interval.
    # To lower-bound their accumulated observed-alive time use each interval's
    # left endpoint, moving one definitely deceased person to each step whose
    # entire timing error window lies in that interval.
    known=h*rr[last]
    for j in range(last):
        a,b=6*j,6*(j+1)
        known+=(rr[j]-rr[j+1])*a
        certain=[t for t,_,_ in steps if a<t-dt and t+dt<b]
        assert len(certain)<=rr[j]-rr[j+1]
        known+=sum(t-dt-a for t in certain)
    # For the opposite extremum everyone whose death is not forced before h
    # may have lived to h. Counting one death per displayed jump suffices.
    possible=h*rr[0]-sum(max(0,h-t-dt) for t,_,_ in steps)
    return known/rr[0],possible/rr[0]

def run(a,b):
    for h in 12,24,30,36:
        d=int_segments(a,h)-int_segments(b,h)
        vl,vu=(sum(z) for z in zip(var_bounds(a,0,h),var_bounds(b,1,h)))
        x,y=incomplete_bounds(a,0,h),incomplete_bounds(b,1,h)
        print(h, 'RMST delta, SE range, widest approx nominal 95%, incomplete outcome contrast range:', *[f'{v:.4f}' for v in [d,sqrt(vl),sqrt(vu),d-1.96*sqrt(vu),d+1.96*sqrt(vu),x[0]-y[1],x[1]-y[0]]])
if __name__=='__main__':
    for i,path in enumerate(sys.argv[1:]):
        run(*load(path,i==1))
