"""Aggregate audit of Lp(a)HORIZON; Python 3 standard library only."""
from fractions import Fraction as F
from math import exp, log, sqrt

n,p=4157,4165  # efficacy by assignment, NEJM Table 2
y,c=511,503
yon,con=380,434  # NEJM Evidence, on-treatment first endpoint
nh,ph,yh,ch=3266,3274,402,403  # baseline >=90 nested efficacy subgroup
sn,sp=4166,4154  # actual-injection safety cohort
ad,ap=1553,1709
d,dp=F('3.5'),F('4.0')  # mean reported exposure, with rounding
assert y-yon==131 and c-con==69
assert (y-yon)-(c-con)==(y-c)-(yon-con)==62

def risk_ratio(a,b,n,p):
    return F(a,n)/F(b,p)

def row(name,a,b,n,p):
    rr=risk_ratio(a,b,n,p)
    rd=100*(F(a,n)-F(b,p))
    se=sqrt(1/a-1/n+1/b-1/p) # crude log risk ratio, not Cox
    ci=tuple(exp(log(float(rr))+i*1.95996398454*se) for i in (-1,1))
    print(f'{name}: {a}/{n} vs {b}/{p}; difference {float(rd):+.4f} pp; RR {float(rr):.5f}; approximate 95% CI {ci[0]:.5f} to {ci[1]:.5f}')
    return rr,se

row('Primary, all follow-up',y,c,n,p)
rr_on=risk_ratio(yon,con,n,p)
rr_low,se_low=row('Baseline 70 to <90',y-yh,c-ch,n-nh,p-ph)
rr_high,se_high=row('Baseline >=90',yh,ch,nh,ph)
rr_inter=float(rr_low/rr_high)
se=sqrt(se_low**2+se_high**2)
print('Crude ratio of stratum risk ratios:',f'{rr_inter:.5f}',tuple(round(exp(log(rr_inter)+i*1.95996398454*se),5) for i in (-1,1)))

for title,a,b,n1,n2 in [('On-treatment, efficacy headcount proxy',yon,con,n,p),('Serious adverse events, actual-injection cohort',ad,ap,sn,sp)]:
    rr=risk_ratio(a,b,n1,n2)
    q=F('0.05')
    print(f'{title}: crude RR {float(rr):.5f}, equal-rate exposure ratio {float(rr):.5f}, mean-exposure proxy {float(rr*dp/d):.5f} ({float(rr*(dp-q)/(d+q)):.5f} to {float(rr*(dp+q)/(d-q)):.5f} from rounding alone)')
    assert rr<1

for a,b,published in [(F('78.4'),F('3.2'),F('77.7')),(F('77.4'),F('3.4'),F('76.6'))]:
    additive=a-b
    ratio=100*(1-(100-a)/(100-b))
    assert round(float(ratio),1)==float(published) and additive!=published
    print(f'Year-one Lp(a): {float(a):.1f}% vs {float(b):.1f}%; additive {float(additive):.1f} pp; ratio scale {float(ratio):.4f}%')
