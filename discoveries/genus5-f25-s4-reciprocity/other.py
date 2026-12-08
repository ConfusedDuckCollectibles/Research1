from reciprocity import *
sol=[]
for yy in (1,4):
 D=[(1,(1,yy,0)),(1,(0,1,yy))]
 for p in box:
  count=constraints(D+p[4])
  if count:sol.append((yy,p[:4],count))
print('signature 1111 surviving',len(sol),sol)
assert not sol
