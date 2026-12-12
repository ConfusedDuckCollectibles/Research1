from el import *
src=open("fastorb.py").read().split('g=defaultdict')[0]
# Keep elliptic point arithmetic in this module; import quaternion operations into a separate dict.
qu={};exec(src,qu)
mQ=qu["mul"];qbar=qu["conj"];units=qu["units"]
for form,((m,n),c)in enumerate(F):
 q,_=quot(m,n,c)
 acts=[(u,v)for u,v in product(units,repeat=2) if mQ(mQ(qbar(u),c),v)==c]
 im={ (iR[addp(tm(m,p),flip(em(c,Q)))],iR[addp(flip(em(cc(c),p)),tm(n,Q))])
      for p,Q in product(R,repeat=2)}
 classes={}
 for i,(a,b) in enumerate(q):
  for v,w in im:
   z=(iR[addp(R[a],R[v])],iR[addp(R[b],R[w])])
   assert z not in classes
   classes[z]=i
 todo=set(range(len(q))); reps=[]
 while todo:
  j=min(todo);a,b=q[j]
  orb={classes[iR[em(qbar(u),R[a])],iR[em(qbar(v),R[b])]] for u,v in acts}
  assert j in orb and orb<=todo
  todo-=orb; reps.append((j,len(orb)))
 print(form,len(acts),reps,file=sys.stderr)
 for j,n in reps:print(form,j,n)

