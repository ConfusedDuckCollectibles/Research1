from alt import *
seen=set();O=[]
for j in range(len(D)):
 if j in seen:continue
 seen.add(j);z=[j]
 for a in z:
  for f in mp:
   b=f[a]
   if b not in seen:z.append(b);seen.add(b)
 O.append((j,len(z)))
print('46',len(D),len(O),eta)
for j,w in O:
 u,v=D[j];uw,uo,B=other_bases(u,v);E=[[ev(a,b,u,v,uw,uo,P) for a,b in B] for P in vpoints]
 order=list(range(46));random.Random(8172+j).shuffle(order)
 print(j,w,*[u for i in order for u in E[i]])
