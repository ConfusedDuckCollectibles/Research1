"""Verify the separated elliptic theta expression in characteristic zero."""
import mpmath as m
from itertools import product
m.mp.dps=45
I=m.j
tau=m.sqrt(2)*I
T=m.matrix([[1,1,1,1],[1,0,2,3],[1,2,0,1],[1,3,1,3]])
bits=list(product((0,1),repeat=4))
def th(a,b,t):
 return sum(m.exp(m.pi*I*((n+a)**2*t+2*(n+a)*b)) for n in range(-14,15))
h=th(0,0,tau)
w=m.exp(m.pi*I/8)
V=[[th(m.mpf(a)/4,m.mpf(b)/2,2*tau)/h for b in (0,1)] for a in range(4)]
for e in bits:
 p=m.matrix(e)
 b=[int(u)%2 for u in T*p]
 c=0
 for j in bits:
  u=m.matrix([2*i+k for i,k in zip(j,e)])
  c+=w**int((u.T*T*u)[0]-2*sum(u[i]*b[i] for i in range(4)))*m.fprod(V[int(u[i])][b[i]] for i in range(4))
 target=m.matrix([m.mpf(i)/2 for i in e])
 direct=0
 for n in product(range(-4,5),repeat=4):
  v=m.matrix(n)+target
  direct+=m.exp((m.pi*I/2*(v.T*(tau*m.eye(4)+T)*v)[0]))
 assert abs(c-direct/h**4)<m.mpf('1e-15'),(e,c,direct/h**4)
 print(e,m.nstr(c,12),flush=True)
