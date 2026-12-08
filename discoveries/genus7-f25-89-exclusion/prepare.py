import gzip,re,math
from fractions import Fraction
data=gzip.open('forms.gz','rt').read()
def ab(s):
 if not s.endswith('w'):return (int(s),0)
 s=s[:-1]
 m=re.fullmatch(r'(-?\d+)([+-]\d*)',s)
 def signed(q):return int(q) if q not in ('','+','-') else (-1 if q=='-' else 1)
 return (int(m[1]),signed(m[2])) if m else (0,signed(s))
classes=[]
for m in re.finditer(r'^&Hlattice \(#(\d+) <-.*\n((?:[^\n]*\n){7}) +\|Aut\| = ([^\n]+)\n +#short vectors:\n *([^\n]+)',data,re.M):
 i=int(m[1]); h=[list(map(ab,t.split()))for t in m[2].splitlines()]
 assert list(map(len,h))==list(range(1,8))
 a=math.prod(int(t.split('^')[0])**int(t.split('^')[1] if '^'in t else 1) for t in m[3].split('*'))
 classes.append((i,a, list(map(int,m[4].split())),h))
assert len(classes)==5225 and [i for i,a,s,h in classes]==list(range(1,5226))
assert sum(Fraction(1,a)for i,a,s,h in classes)==Fraction(160120367,165888)
for i,a,s,h in classes:
 print(i,a,s[0],s[1],*[z for row in h for p in row for z in p])
