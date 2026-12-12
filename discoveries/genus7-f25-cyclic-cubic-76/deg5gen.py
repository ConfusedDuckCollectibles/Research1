exec(open('cycgen.py').read().split('P2=places')[0])
def trim(v):
 v=list(v)
 while v and not v[-1]:v.pop()
 return v
def quadchar_eval(A0,B0,p,ip):
 if ip==0:
  x,y=p;return A[pol(A0,x)][M[y][pol(B0,x)]]
 a,b=PP[ip];x,y=p
 if b:
  if x!=a or y==b:return A[pol(A0,x)][M[y][pol(B0,x)]]
  from math import comb
  def tay(f,j):
   r=0
   for i in range(j,len(f)):
    r=A[r][M[M[f[i]][comb(i,j)%5]][pw(x,i-j,Fmul)]]
   return r
  Y0=Y[p]
  def cof(k):
   w=tay(A0,k)
   for i in range(k+1):w=A[w][M[tay(B0,i)][Y0[k-i]]]
   return w
  assert all(cof(j)==0 for j in range(3))
  return cof(3)
 if x==a:return M[pol(B0,x)][M[Fs(a,1)][Fs(a,1)]]
 temp=A[pol(A0,x)][M[y][pol(B0,x)]]
 d=A[x][Fneg(a)];return M[temp][inv[M[d][d]]]
def lverts(ip):
 if ip==0:
  return [([1],[]),([0,1],[]),([0,0,1],[]),([],[1]),([],[0,1])]
 a,b=PP[ip]
 if not b:
  return [([Fneg(a),1],[]),([0,Fneg(a),1],[]),([0,0,Fneg(a),1],[]),([],[1]),([],[0,1])]
 from math import comb
 V=Y[PP[ip]][:3]
 powf=[[1], [Fneg(a),1], [M[a][a],Fneg(M[2][a]),1], [Fneg(pw(a,3,Fmul)),M[3][M[a][a]],Fneg(M[3][a]),1]]
 result=[]
 for j in range(2):
  result.append(([0]*j+powf[3],[]))
 for j in range(3):
  # Truncated Taylor expansion of x^j*y around +P.
  vs=[0]*3
  for k in range(j+1):
   for z in range(3-k):
    v=M[M[comb(j,k)%5][pw(a,j-k,Fmul)]][V[z]]
    vs[z+k]=A[vs[z+k]][v]
  p=[0]*3
  for k,q in enumerate(vs):
   for j0,z in enumerate(powf[k]):p[j0]=A[p[j0]][M[z][q]]
  result.append((p,[0]*j+[1]))
 return result
print(C,eta,cube,omega)
for ip in range(36):
 w=lverts(ip);assert len(w)==5
 simple=4 if ip==0 else 1 if PP[ip][1] else 2
 print(ip,simple,*[quadchar_eval(a,b,p,ip) for p in PP[1:] for a,b in w])
