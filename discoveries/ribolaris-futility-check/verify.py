"""Independent aggregate reanalysis of public RIBOLARIS counts and frozen SAP examples."""
from math import exp, log, factorial, comb
from fractions import Fraction as Q

def masses(mu,nlast):
    p=[exp(-mu)]
    for n in range(1,nlast+1):
        p.append(p[-1]*mu/n)
    return p

# Outcome-free accounting. Separate the actual protocol allocation from its unknown
# overlap with preoperative events and from any claim of avoiding chemotherapy in practice.
assert 1100-2-41-2==1055 and 547+508==1055
assert 755+297==1052 and 367+297-118==546
assert 547-546==1
print('Protocol omissions:',Q(547,1055),Q(547,1100))
joint=range(max(0,547+634-1100),min(547,634)+1)
valid=[]
for both in joint:
    cells=(both,547-both,634-both,1100-547-634+both)
    assert min(cells)>=0 and sum(cells)==1100
    valid.append(cells[1])
assert (min(valid),max(valid))==(0,466)
print('Omissions with no reported grade 3+ preoperative adverse event:',min(valid),max(valid), 'out of 1100')
print('At least this many protocol omitters had a grade 3+ event:',min(joint))
print('Net difference from hypothetical baseline ROR >60-only classification:',367-118,'of 1052 (not actual usual care)')

months=[300*12,500*12,500*12]
def check(monthrate):
    p,q,r=[masses(m*monthrate,19) for m in months]
    ia1=sum(p[:9])
    both=sum(p[i]*q[j] for i in range(9) for j in range(20-i))
    primary=sum(p[i]*q[j]*sum(r[:18-i-j]) for i in range(9) for j in range(18-i))
    # Independent computation: conditional multinomial allocation of all events
    # given the count by 800 or 1300 patient-years. Only the first IA cap
    # matters at the primary-analysis threshold because 17 is below 20.
    e=masses(800*12*monthrate,19)
    h=masses(1300*12*monthrate,17)
    B=lambda n,max_i,v:sum(comb(n,i)*v**i*(1-v)**(n-i) for i in range(min(n,max_i)+1))
    other=sum(e[n]*B(n,8,300/800) for n in range(20))
    otherp=sum(h[n]*B(n,8,300/1300) for n in range(18))
    assert abs(both-other)<1e-13 and abs(primary-otherp)<1e-13
    return 1-ia1, ia1-both, both, primary

null_rate=.001644
m=masses(1300*12*null_rate,18)
assert sum(m[:18])<.05<sum(m[:19])
print('Exact nominal primary boundary: 17, unadjusted p(17) =',sum(m[:18]))
print('5y DMFS, stop1, stop2 unconditional, continue, primary+ unconditional')
for s in (.80,.85,.90,.906,.92,.95,.96):
    rate=null_rate if s==.906 else 1-exp(log(s)/60)
    print(f'{s:.3f}',*[f'{v:.6f}' for v in check(rate)])
