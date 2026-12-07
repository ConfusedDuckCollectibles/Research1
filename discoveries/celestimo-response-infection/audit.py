from fractions import Fraction as F
from math import sqrt
import numpy as np
# For each arm: randomized size and response percentages, safety size and rates.
inputs=[(204,93.1,88.2,203,35.0,16.7,76.8),
        (200,76.5,64.0,195,17.4,5.6,63.6)]
def matching(n,pct):
    p=F(str(pct))
    possibilities=[i for i in range(n+1) if abs(F(100*i,n)-p)<=F(1,20)]
    assert len(possibilities)==1,(n,pct,possibilities)
    return possibilities[0]
def arm(z):
    n,orr,cr,s,infect,covid,adverse=z
    r,c=[matching(n,p) for p in (orr,cr)]
    return (n,s,(n-r,r-c,c),matching(s,infect),matching(s,covid),matching(s,adverse))
A,B=map(arm,inputs)
def tables(arm,lo,hi):
    n,s,r,*_=arm
    for x in range(r[0]+1):
     for y in range(r[1]+1):
      for z in range(max(0,lo-x-y),min(r[2],hi-x-y)+1):
       yield (r[0]-x,x,r[1]-y,y,r[2]-z,z)
def rd(x,y):
    return min(x)-max(y),max(x)-min(y)
def fraction(nums,n):
    return [F(int(a),n) for a in nums]
def score_at(x,y,s):
    z=np.sign(np.subtract.outer(s,s))+1
    pair=x@z@y.T
    return int(pair.min()),int(pair.max())
def intervals(c,n):
    z=1.959963984540054
    p=c/n; den=1+z*z/n; h=z*sqrt((p*(1-p)+z*z/(4*n))/n)
    return ((p+z*z/(2*n)-h)/den,(p+z*z/(2*n)+h)/den)
def newcombe(a,n,b,m):
    al,au=intervals(a,n);bl,bu=intervals(b,m);x=a/n;y=b/m
    return x-y-sqrt((x-al)**2+(bu-y)**2),x-y+sqrt((au-x)**2+(y-bl)**2)
def check():
    fmt=lambda x: tuple(round(float(v)*100,4) for v in x)
    print('Recovered margins:',A,B)
    for a in (A,B):
      n,s,r,p,c,_=a
      print('non-COVID grade 3/4 infection affected counts: safety set', (p-c,p),'plus unknown randomized statuses',(p-c,p+n-s))
    print('Non-COVID severe infection RD (%) safety set:',fmt(rd(fraction((A[3]-A[4],A[3]),A[1]),fraction((B[3]-B[4],B[3]),B[1]))))
    print('Non-COVID severe infection RD (%) all randomized:',fmt(rd(fraction((A[3]-A[4],A[3]+A[0]-A[1]),A[0]),fraction((B[3]-B[4],B[3]+B[0]-B[1]),B[0]))))
    cis=[newcombe(i,A[1],j,B[1]) for i in range(A[3]-A[4],A[3]+1) for j in range(B[3]-B[4],B[3]+1)]
    print('Non-COVID grade 3/4 safety-set Newcombe sensitivity envelope:',fmt((min(x[0] for x in cis),max(x[1] for x in cis))))
    print('Observed grade 3/4 infection RD CI (%)',fmt(newcombe(A[3],A[1],B[3],B[1])))
    for tag,acol,bcol in [('infection',(A[3],A[3]+1),(B[3],B[3]+5)),
                            ('non-COVID infection',(A[3]-A[4],A[3]+1),(B[3]-B[4],B[3]+5)),
                            ('any grade 3/4 adverse event',(A[5],A[5]+1),(B[5],B[5]+5))]:
      x=np.array(list(tables(A,*acol)),dtype='int64');y=np.array(list(tables(B,*bcol)),dtype='int64')
      cA=(int(x[:,4].min()),int(x[:,4].max()));cB=(int(y[:,4].min()),int(y[:,4].max()))
      print(tag,'Tables:',len(x),len(y),'CR without harm counts',cA,cB,'RD range:',fmt(rd(fraction(cA,A[0]),fraction(cB,B[0]))))
      if tag=='infection':
       for u,s in [('Response first',[1,0,3,2,5,4]),('Infection first',[3,0,4,1,5,2]),
                   ('Subtract two response steps for an infection',[2,0,3,1,4,2])]:
        vals=score_at(x,y,s)
        print(u,'twice-win bounds',vals,'win probability, percent:',fmt(fraction(vals,2*A[0]*B[0])))
if __name__=='__main__':check()
