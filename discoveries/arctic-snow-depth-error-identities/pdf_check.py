"""Check key inputs against the PDF, independent of XML extraction."""
import sys
from decimal import Decimal as D
from pathlib import Path
from re import findall

s=Path(sys.argv[1]).read_text()
tables={}
for key,stop in ((3,"Figure 4."),(5,"are shown in Fig. 7"),(6,"The results indi")):
    start=s.index({3:"Table 3. Evaluation",5:"Table 5. Accuracy",6:"Table 6. Comparison"}[key])
    t=s[start:start+9500]
    t=t[:t.find(stop)] if stop in t else t[:4200]
    tables[key]=t
def vectors(text,metric,n):
    return [tuple(D(v) for v in r) for r in findall(
        rf'(?m)\b{metric}\s+'+r'\s+'.join([r'(-?\d+\.\d+)']*n),text)]
t3,t5,t6=[tables[k] for k in (3,5,6)]
assert [v[-1] for v in vectors(t3,"RMSE",7)][:3]==[D(v) for v in ("7.59","6.70","7.79")]
assert [v[-1] for v in vectors(t3,"MAE",7)][:3]==[D(v) for v in ("8.55","7.37","9.15")]
assert [v[3] for v in vectors(t5,"MAE",4)][:3]==[D(v) for v in ("8.06","6.39","7.24")]
for m,b in zip(vectors(t6,"RMSE",5)[0],vectors(t6,"bias",5)[0]):
    print((m*m-b*b).sqrt().quantize(D(".0001")),end=' ')
print("\nKey PDF rows agree with XML inputs")
