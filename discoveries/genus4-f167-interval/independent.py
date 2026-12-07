"""Plain integer point and genus checks with no SymPy dependency."""
p=167
def dot(f,x):
    s=0
    for a in f[::-1]: s=(s*x+a)%p
    return s
def prod(f,g):
    z=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g): z[i+j]=(z[i+j]+a*b)%p
    return z
def rem(f,g):
    f=f[:]
    while len(f)>=len(g):
        c=f[-1]*pow(g[-1],-1,p)%p
        for i,v in enumerate(g):f[i+len(f)-len(g)]=(f[i+len(f)-len(g)]-c*v)%p
        while f and f[-1]==0: f.pop()
    return f
def squarefree(f):
    g=[i*f[i]%p for i in range(1,len(f))]
    while g: f,g=g,rem(f,g)
    return len(f)==1
F=[126,5,0,1]
A=[73,53,53,71]
B=[82,1]
U=prod(A,A)
V=prod(F,prod(B,B))
R=[(a-b)%p for a,b in zip(U,V+[0])]
assert len(R)==7 and R[-1] and squarefree(F) and squarefree(R)
root=[0]*p
for w in range(p):root[w*w%p]+=1
affine=sum(root[5*(dot(A,x)+(x+82)*y)%p] for x in range(p) for y in range(p)
           if y*y%p==dot(F,x))
infinity=root[5*71%p]
assert (affine,infinity)==(263,2)
print('Squarefree norm',R,'; cover count',affine,'+',infinity)
