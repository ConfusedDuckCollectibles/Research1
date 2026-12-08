from twodiv import *
from ast import literal_eval
from collections import Counter
h=Counter()
for l in open('final'+str(mod)+'.txt'):
 if not l.startswith('REMAIN '):continue
 import re
 rest=l[7:]
 # Preserve the Python tuple boundaries with token nesting.
 import io,tokenize
 vv=[];start=0;dep=0
 for t in tokenize.generate_tokens(io.StringIO(rest+'\n').readline):
  vl=t.string
  if vl in ('(', '['):
   if not dep:start=t.start[1]
   dep+=1
  elif vl in (')',']'):
   dep-=1
   if not dep:vv.append(literal_eval(rest[start:t.end[1]]))
  elif dep==0 and t.type==tokenize.NUMBER:vv.append(int(vl))
 key,f,br,c,L,k,n1,n2,n3,p=vv
 q=br[0][0]
 assert q is not None and neg[q]==br[1][0]
 phi,_,_,_,_,evv=over(F,add,mul,iv,neg,rr)(f)
 pp=[(x,y)for x in F for y in rr[phi(x)]]+[None]
 z=[evv(q,c,L,k,P) for P in pp]
 assert z.count(None)==2
 U=2+3*sum(v in cube for v in z if v is not None)
 tr=(26-key[1]-U)//2
 assert (26-key[1]-U)%2==0
 h[key,tr]+=1
 print(key,f,br,'quotient U',U,'R/σ trace',tr)
print(h)
assert h=={((-1,-6,2),-6):4,((1,-6,2),-6):4}
