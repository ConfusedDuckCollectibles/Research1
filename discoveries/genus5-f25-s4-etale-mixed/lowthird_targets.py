from filter import quartics
pairs=set()
for row in open('bridged2.txt'):
 if row.startswith('LOW '):
  v=row.split();pairs.add(tuple(map(int,v[5:7])))
for n1,n2 in sorted(pairs):
 p1,p2=(32-n1)//2,(640-n2)//2
 a=(p1-8)//2;b=(p2+216-4*p1)//4;e=(a*a-b)//2
 for c in sorted({c for c,d in quartics(p1,p2)}):
  t3=8*(a**3-3*a*e-3*c+3*b+3*a+4)
  print(n1,n2,15392-2*(t3-75*p1))
