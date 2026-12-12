exec(open('init.py').read().split('# choose Morita')[0])
from itertools import product
def product_o(a,b):
 return tuple(oi*m(O*Matrix(a),O*Matrix(b)))
units=[(1,0,0,0),(0,1,0,0),(-1,-1,0,0),(-1,0,0,0),(0,-1,0,0),(1,1,0,0)]
table={3:[(-2,-1,0,0),(-2,-2,-1,2)],6:[(-3,-3,-1,2),(-2,-3,-2,3),(-3,-2,-1,2),(-2,-3,-1,3)]}
def deg(c):
 return (Matrix(c).T*G*Matrix(c))[0]/2
norms={1:set(),3:set(),6:set()}
H=[list(map(int,G.row(i)))for i in range(4)]
assert all(12*G.inv()[i,i]<16 for i in range(4))
for x in product(range(-4,5),repeat=4):
 d=sum(x[i]*H[i][j]*x[j] for i in range(4)for j in range(4))
 if d//2 in norms and d%2==0:norms[d//2].add(x)
assert norms[1]==set(units)
with open('orbitsets.txt','w')as f:
 for norm,cs in table.items():
  count=0
  out=set()
  for c in cs:
   assert deg(c)==norm
   orb={product_o(product_o(a,c),b)for a in units for b in units}
   assert out.isdisjoint(orb)
   out|=orb;count+=len(orb)
  assert out==norms[norm] and count==len(out)
  for c in sorted(out):print(norm,*c,file=f)
