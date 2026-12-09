"""Score-bin reconstruction from the public aggregate Extended Data Figure 3B workbook."""
from fractions import Fraction as F
from itertools import accumulate
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import argparse
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('source',type=Path,help='41591_2026_4765_MOESM10_ESM.xlsx')
args=p.parse_args()
ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with ZipFile(args.source) as src:
    ss=[''.join(e.itertext()) for e in ET.fromstring(src.read('xl/sharedStrings.xml'))]
    # Read only the published aggregate worksheet, not individual physician rows.
    workbook=ET.fromstring(src.read('xl/workbook.xml'))
    names=[x.attrib['name'] for x in workbook.findall('x:sheets/x:sheet',ns)]
    assert names==['ExtendedFig3A','ExtendedFig3B']
    histogram=ET.fromstring(src.read('xl/worksheets/sheet2.xml'))
    rows=[]
    for row in histogram.findall('.//x:row',ns):
        values=[]
        for c in row:
            v=c.find('x:v',ns)
            if v is not None:
                values.append(ss[int(v.text)] if c.get('t')=='s' else v.text)
        if len(values)==6:rows.append(values)
# One vignette response per scored case; each completing physician reviewed 5.
# Published set-level means 28.00% of 200 and 49.44% of 180 uniquely fix these totals.
den=dict(Control_incorrect=144,Control_correct=56,AI_incorrect=91,AI_correct=89)
C={}
for label,*raw in rows:
    count=[]
    for v in raw:
        options=[k for k in range(den[label]+1) if abs(F(k,den[label])-F(v))<F(1,10**7)]
        assert len(options)==1
        count.extend(options)
    assert len(count)==5 and sum(count)==den[label]
    C[label]=count
assert set(C)==set(den)
for arm,top1 in [('Control',44),('AI',60)]:
    good,wrong=C[arm+'_correct'],C[arm+'_incorrect']
    G,W=sum(good),sum(wrong)
    g,w=sum(good[3:]),sum(wrong[3:])
    win=sum(2*v*sum(wrong[:i])+v*wrong[i] for i,v in enumerate(good))
    auc=F(win,2*G*W)
    # Independent ROC trapezoids over the five descending thresholds.
    tp=[0]+list(accumulate(reversed(good)));fp=[0]+list(accumulate(reversed(wrong)))
    assert auc==sum(F((fp[i+1]-fp[i])*(tp[i+1]+tp[i]),2*G*W) for i in range(5))
    lower,upper=max(0,top1+g-G),min(g,top1)
    print(arm,'correct bins:',good,'incorrect bins:',wrong)
    print('  total accuracy',F(G,G+W),'ordinal AUC',float(auc))
    print('  high confidence: correct',g,'wrong',w,'precision',F(g,g+w),'wrong response rate',F(w,G+W))
    print('  first-listed accuracy among high confidence: bounds',F(lower,g+w),F(upper,g+w))
    print('  threshold coverage, correct, wrong',
        [(i+1,sum(good[i:])+sum(wrong[i:]),sum(good[i:]),sum(wrong[i:])) for i in range(5)])
# Response-level partial identification, allowing all 8 missing physicians and all
# their scores to vary. No assignment roster or independence required for this step.
def diff_bounds(na,nc):
    lo=[];hi=[]
    for x in range(9):
        ma,mc=5*x,5*(8-x)
        lo.append(F(na,180+ma)-F(nc+mc,200+mc))
        hi.append(F(na+ma,180+ma)-F(nc,200+mc))
    return min(lo),max(hi)
for label,a,c in [('broad accuracy',89,56),('high confidence incorrect',60,39),('top-one success',60,44)]:
    b=diff_bounds(a,c)
    print(label,'all possible allocations / missing outcomes hypothetical rate-difference bounds:',
          [round(100*float(x),5) for x in b],'percentage points')
