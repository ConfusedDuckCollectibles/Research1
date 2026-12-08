from orbit4 import *
P={int(s,16) for s in open('masks-2.txt')}
assert len(P)==24916
Q,n=quotient(sorted(P))
assert n==len(P)
assert all(transf(x,t) in P for x in P for t in T)
print('minimal pair mask orbits',len(Q), 'coverage',n)
open('masks-2-reps.txt','w').write(''.join(f'{x:064x}\n' for x,_ in Q))
