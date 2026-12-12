exec(open('init.py').read().split('# choose Morita')[0])
from itertools import product
def product_o(a,b):
 return tuple(oi*m(O*Matrix(a),O*Matrix(b)))
units=[(1,0,0,0),(0,1,0,0),(-1,-1,0,0),(-1,0,0,0),(0,-1,0,0),(1,1,0,0)]
H=[list(map(int,G.row(i)))for i in range(4)]
assert all(18*G.inv()[i,i]<25 for i in range(4))
N={x for x in product(range(-4,5),repeat=4)if sum(x[i]*H[i][j]*x[j]for i,j in product(range(4),repeat=2))==18}
with open('orb9.txt','w')as f:
 k=0
 while N:
  c=min(N);orb={product_o(product_o(a,c),b)for a in units for b in units}
  assert orb<=N;N-=orb
  print(k,*c,len(orb)); 
  for a in sorted(orb):print(k,*a,file=f)
  k+=1
