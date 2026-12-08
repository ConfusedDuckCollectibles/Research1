from filter import quartics
pairs=set()
for row in open('lowthird2.txt'):
 if row.startswith('THIRD LOW '):
  v=row.split();pairs.add((*map(int,v[6:8]),int(v[-1])))
for n1,n2,n3 in sorted(pairs):
 p1,p2=(32-n1)//2,(640-n2)//2
 a=(p1-8)//2;b=(p2+216-4*p1)//4;e=(a*a-b)//2
 for c,d in quartics(p1,p2):
  s3=a**3-3*a*e-3*c
  t3=8*(s3+3*b+3*a+4);p3=t3-75*p1
  if 15392-2*p3!=n3:continue
  s4=a*s3-e*b-c*a-4*d
  t4=16*(s4+4*s3+6*b+4*a+4)
  p4=t4-100*(p2+200)+5000
  print(n1,n2,n3,391680-2*p4)
