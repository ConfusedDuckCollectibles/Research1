p=89
chi=[0]+[1 if pow(i,(p-1)//2,p)==1 else -1 for i in range(1,p)]
curves={}
for a in range(p):
 for b in range(p):
  d=(4*a**3+27*b*b)%p
  if not d:continue
  j=1728*4*a**3*pow(d,-1,p)%p
  if j in curves:continue
  pts=[(x,y) for x in range(p) for y in range(p) if (y*y-x**3-a*x-b)%p==0]
  if len(pts)==107:curves[j]=(a,b,pts)
def plus(P,Q,a):
 if P is None:return Q
 if Q is None:return P
 (x,y),(z,w)=P,Q
 if x==z and (y+w)%p==0:return None
 m=(3*x*x+a)*pow(2*y,-1,p)%p if P==Q else (w-y)*pow(z-x,-1,p)%p
 u=(m*m-x-z)%p
 return u,(m*(x-u)-y)%p
def dataset(a,pts,Q):
 if Q is None:return [[1,x,y,x*x%p,x*y%p,x**3%p] for x,y in pts]+[[0,0,0,0,0,1]]
 z,w=Q
 out=[]
 for x,y in pts:
  if x!=z:
   u=(y+w)*pow(x-z,-1,p)%p
   out.append([1,x,y,x*x%p,u,u*u%p])
  elif y==w:out.append([0,0,0,0,0,1])
  else:
   assert y==-w%p and w
   u=(3*z*z+a)*pow(2*y,-1,p)%p
   out.append([1,x,y,x*x%p,u,u*u%p])
 return out+[[0,0,0,1,0,0]]
if __name__=='__main__':
 assert len(curves)==3,curves.keys()
 for j,(a,b,pts) in curves.items():
    triple={plus(plus(P,P,a),P,a) for P in pts}|{None}
    assert len(triple)==36
    Q=next(P for P in pts if P not in triple)
    assert Q[1]!=0
    for i,R in enumerate((None,Q)):
      A=dataset(a,pts,R)
      assert len(A)==108
      print(f"{j:2} {a:2} {b:2} {i} {R}")
      with open(f"base-{j}-{i}.txt",'w') as F:
       for l in A: print(*l,file=F)
