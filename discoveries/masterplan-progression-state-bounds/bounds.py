from fractions import Fraction as F
from itertools import product
N={'I':49,'C':25}
# Figure 3 printed risk tables, (at risk, cumulative censored), at 3-month steps through 24 months.
TABLE={
 ('pfs','I'):[(49,0),(44,2),(38,2),(31,2),(23,2),(19,3),(15,4),(12,5),(10,5)],
 ('pfs','C'):[(25,0),(20,0),(15,0),(7,0),(5,0),(4,0),(2,1),(1,1),(1,1)],
 ('os','I'):[(49,0),(47,2),(47,2),(45,2),(37,2),(35,3),(26,6),(20,8),(17,9)],
 ('os','C'):[(25,0),(23,0),(21,0),(17,0),(16,0),(12,0),(7,2),(5,3),(4,4)],
}
def component(k,arm,j):
 n,c=TABLE[k,arm][j];d=N[arm]
 return F(n,d),F(n+c,d)
def diff(U,V):
 return U[0]-V[1],U[1]-V[0]
def bar(T):
 return ', '.join(f'{float(v)*100:+.2f}' for v in T)
def output():
 print('Snapshot bounds (pp), with outcomes after censoring unrestricted.')
 for j in range(1,9):
  P,O=[{a:component(k,a,j) for a in ['I','C']} for k in ['pfs','os']]
  D={a:tuple(max(0,x) for x in diff(O[a],P[a])) for a in ['I','C']}
  # Independent enumeration of integer counts, requiring PFS <= OS.
  independently=[]
  for a in ['I','C']:
   d=N[a];ns,cs=TABLE['os',a][j];np,cp=TABLE['pfs',a][j]
   vals=[F(s-p,d) for s,p in product(range(ns,ns+cs+1),range(np,np+cp+1)) if s>=p]
   independently.append((min(vals),max(vals)))
  assert tuple(independently)==(D['I'],D['C'])
  print(f'{3*j:2d} mo  OS {bar(diff(O["I"],O["C"]))}   PFS {bar(diff(P["I"],P["C"]))}   alive with prior progression {bar(diff(D["I"],D["C"]))}')
if __name__=='__main__':output()
