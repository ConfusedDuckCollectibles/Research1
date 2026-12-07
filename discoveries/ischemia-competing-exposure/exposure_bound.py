"""Interval-envelope test of equal cause-specific hazards from public CIFs."""
from fractions import Fraction as F
# ISCHEMIA-EXTEND eTable 2, values in hundredths of a percentage point.
vi=[0,74,132,226,285,402,512,650,782,972,1154,1295,1576]
vc=[0,43,97,240,355,520,671,839,1031,1199,1359,1535,1711]
ni=[0,8,39,66,122,227,345,470,560,626,716,853,910]
nc=[0,0,8,47,82,134,224,312,423,512,617,729,809]
T=[0,F(1,2)]+list(range(1,12))
assert len(T)==len(vi)==len(vc)==len(ni)==len(nc)
def bounds(x,i):
    if i==0:return F(0),F(0)
    return max(0,F(x[i])-F(1,2)),F(x[i])+F(1,2)
def S(view,v_other,i):
    if i==0:return F(10000),F(10000)
    a,b=bounds(view,i); c,d=bounds(v_other,i)
    return 10000-b-d,10000-a-c
def calc(I_C,C_C,I_oth,C_oth,title, horizon=12):
    ups=[]; lows=[]; uw=[]; lw=[]
    for j in range(1,horizon+1):
        rlo=S(I_C,I_oth,j)[0]/S(C_C,C_oth,j-1)[1]
        rhi=S(I_C,I_oth,j-1)[1]/S(C_C,C_oth,j)[0]
        dmin=max(0,bounds(C_C,j)[0]-bounds(C_C,j-1)[1])
        dmax=bounds(C_C,j)[1]-bounds(C_C,j-1)[0]
        ups.append((rhi-1)*(dmax if rhi>=1 else dmin))
        lows.append((rlo-1)*(dmin if rlo>=1 else dmax))
        uw.append(rhi*dmax); lw.append(rlo*dmin)
    # Using F_C+contrast cancels common increment uncertainty to a tighter bound.
    c0,c1=bounds(C_C,horizon)
    i0,i1=bounds(I_C,horizon)
    exp_lo=sum(lows);exp_hi=sum(ups)
    h_min=i0/min(sum(uw),c1+exp_hi)
    h_max=i1/max(sum(lw),c0+exp_lo)
    print(title, 'observed difference point and rounded range (pp)',float(F(I_C[horizon]-C_C[horizon],100)),float((i0-c1)/100),float((i1-c0)/100))
    print(title, 'equal hazard exposure bound (pp)',float(exp_lo/100),float(exp_hi/100))
    print(title, 'lower bound on supremum and upper bound on infimum of instantaneous hazard ratio under compatible curves',float(h_min),float(h_max))
    if i0-c1>exp_hi:print(title, 'upper bound separated by',float((i0-c1-exp_hi)/100),'percentage points')
    if i1-c0<exp_lo:print(title, 'lower bound separated by',float((exp_lo-(i1-c0))/100),'percentage points')
    return (exp_lo,exp_hi)
n=calc(ni,nc,vi,vc,'11y non-CV')
v=calc(vi,vc,ni,nc,'11y CV')
calc(ni,nc,vi,vc,'6y non-CV',7)
calc(ni,nc,vi,vc,'1y non-CV',2)
# Compare independent one-number certificate: monotone interval survival upper
# ratio applied to the entire conservative CIF. This is weaker.
maxS=max(S(ni,vi,j-1)[1]/S(nc,vc,j)[0] for j in range(1,len(T)))
print('global greatest possible survival ratio:',float(maxS))
print('global maximum non-CV exposure difference (pp)',float((maxS-1)*bounds(nc,12)[1]/100))
assert n[1] < bounds(ni,12)[0]-bounds(nc,12)[1]
assert v[0] > bounds(vi,12)[1]-bounds(vc,12)[0]
