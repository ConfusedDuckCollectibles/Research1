"""Descriptive audit of publicly tabulated CARDIO-TTRansform counts."""
from fractions import Fraction as F
from math import exp, log, sqrt
import re, sys

# NEJM primary report Table 2 and Figure 2. The off-baseline patient-with-event
# counts are obtained by subtraction, not read as numbers of recurrent events.
TOTAL={"drug":(715,381,210), "placebo":(717,392,231)}
ON={"drug":(410,209,105), "placebo":(409,171,107)}
OFF={arm:tuple(x-y for x,y in zip(TOTAL[arm],ON[arm])) for arm in TOTAL}
assert OFF=={"drug":(305,172,105),"placebo":(308,221,124)}

# Nature Medicine Figure 1, the recurrent composite; not the mortality risk sets.
RISK={
 "off_drug": (305,304,302,297,294,286,281,275,272,267,259,255,244,236,228),
 "off_placebo":(308,306,298,292,286,282,277,269,262,255,251,238,227,220,210),
 "on_drug": (410,410,405,402,391,390,386,381,377,370,365,364,361,358,344),
 "on_placebo":(409,405,399,389,385,380,373,363,359,357,350,344,334,331,325),
}
def follow(r):
    assert len(r)==15 and all(x>=y for x,y in zip(r,r[1:]))
    return 10*sum(r[1:]),10*sum(r[:-1])
def rate_limits(M, arm):
    (n,e,u)=M[arm]
    return (e,u,e-u)
def contrasts(M):
    d,p=M["drug"],M["placebo"]
    return tuple(F(100)*(F(x,d[0])-F(y,p[0])) for x,y in zip(rate_limits(M,"drug"),rate_limits(M,"placebo")))

def independent_first_event_or(M):
    d,p=M["drug"],M["placebo"]
    return log(d[2]/(d[0]-d[2]))-log(p[2]/(p[0]-p[2])),(1/d[2]+1/(d[0]-d[2])+1/p[2]+1/(p[0]-p[2]))

for group,source in (("off",OFF),("on",ON),("all",TOTAL)):
    d,p=source["drug"],source["placebo"]
    events=(rate_limits(source,"drug"),rate_limits(source,"placebo"))
    difference=tuple(x-y for x,y in zip(*events))
    assert difference[0]==sum(difference[1:])
    print(group,'drug events/people/repeats',events[0],'placebo',events[1])
    print('difference in counts',difference,'per 100 enrolled',
          [round(float(x),5) for x in contrasts(source)])
    if group=="all": continue
    dmin,dmax=follow(RISK[group+"_drug"]);pmin,pmax=follow(RISK[group+"_placebo"])
    # For monotone numbers at risk, every per-interval contribution is bounded
    # between ten weeks times its closing and opening count.
    frame_exp=(F(dmin,pmax),F(dmax,pmin))
    # Independent form: remove person-weeks lost from the maximum if everyone
    # stayed, assuming all within-interval removals occur at either interval end.
    for arm,lo,hi in (("drug",dmin,dmax),("placebo",pmin,pmax)):
        r=RISK[group+"_"+arm]
        loss=[x-y for x,y in zip(r,r[1:])]
        assert (lo,hi)==tuple(140*r[0]-sum(m*w for m,w in zip(loss,ws))
                              for ws in (range(140,0,-10),range(130,-1,-10)))
    rr=(F(d[1]*pmin,p[1]*dmax),F(d[1]*pmax,p[1]*dmin))
    assert rr==(F(d[1],p[1])/frame_exp[1],F(d[1],p[1])/frame_exp[0])
    print('person weeks', (dmin,dmax),(pmin,pmax),
          'exposure ratio bounds',*[f'{float(x):.7f}' for x in frame_exp])
    print('crude event rate ratio bounds',*[f'{float(x):.7f}' for x in rr])
    if group=="on":
        # Largest number expected under crude placebo rate times the maximum
        # available relative time at risk. Not a significance test.
        excess=d[1]-p[1]*frame_exp[1]
        assert excess>27
        missing=d[1]/float(frame_exp[1])-p[1]
        print('observed minus equal-rate expectation at the largest exposure ratio',
              f'{float(excess):.7f}','and extra placebo counts needed at that ratio',f'{missing:.7f}')

interaction=tuple(x-y for x,y in zip(contrasts(ON),contrasts(OFF)))
assert interaction[0]==sum(interaction[1:])
print('on minus off, events/people/repeats per 100',*[f'{float(x):.7f}' for x in interaction])
print('proportion of raw additive interaction in repeats',f'{float(interaction[2]/interaction[0]):.7f}')
d, dv=independent_first_event_or(ON)
p, pv=independent_first_event_or(OFF)
print('crude first-event odds ratio-of-ratios (nominal Wald, no censoring adjustment)',
      *[f'{exp(x):.7f}' for x in (d-p,d-p-1.96*sqrt(dv+pv),d-p+1.96*sqrt(dv+pv))])

if len(sys.argv)==3:
    # Independent rendering-independent check of the PDF text. Pass
    # pdftotext -layout output from the primary and secondary full texts.
    primary=open(sys.argv[1]).read()
    secondary=open(sys.argv[2]).read()
    tests=(r'210 \(29.4\)\s+231 \(32.2\)',r'105/410 \(25.6\)\s+107/409 \(26.2\)',
           r'381\s+392\s+Rate ratio:',r'209\s+171\s+Rate ratio:',
           r'172/305\s+221/308')
    assert all(re.search(x,primary) for x in tests)
    for r in RISK.values():
        assert re.search(r'\b'+r'\s+'.join(map(str,r))+r'\b',secondary)
    print('Both public PDF transcriptions verified.')
