from fractions import Fraction as F

import struct,io,zipfile,sys
def ref(a):return F(str(a))
def read_emf(raw):
 out={}
 i=0
 while i<len(raw):
  t,l=struct.unpack_from('<II',raw,i)
  assert l>=8 and i+l<=len(raw)
  b=raw[i:i+l]
  if t==84:
   x,y,n,pos=struct.unpack_from('<iiII',b,36)
   out.setdefault(y,[]).append((x,b[pos:pos+2*n].decode('utf-16-le').strip()))
  i+=l
 return {y:[s for x,s in sorted(row)] for y,row in out.items()}
with zipfile.ZipFile(sys.argv[1]) as z:
 doc=z.read("TRC2-12-e70197-s003.docx")
with zipfile.ZipFile(io.BytesIO(doc)) as z:
 s3=read_emf(z.read('word/media/image1.emf'))
 s4=read_emf(z.read('word/media/image2.emf'))
main=[['.688','.728','.973','.998'],['.826','.890','.864','.907'],['.770','.896','.862','.934']]
S3=[]; S4=[]
for i,typ in enumerate(['Memory','Speed','Reasoning']):
 v=[(s,b) for s,b in s3.items() if b[0]==typ and len(b)==10]
 (_,b),=v
 z=[r[1] for k,r in sorted(s3.items()) if r[0].startswith(typ+' x Baseline Age Cat') and r[1]!='-ref-']
 S3.append([b[-3],*z])
 v=[(s,b) for s,b in s4.items() if b[0]==typ and len(b)==10]
 (_,b),=v
 z=[r[1] for k,r in sorted(s4.items()) if r[0].startswith(typ+' x Baseline Age Cat') and r[1]!='-ref-']
 S4.append([b[-3],*z])
def agefits(row):
 f=list(map(ref,row))
 h=F(1,200) # nearest hundredth
 for j,z in enumerate(f):
  if j==0: yield z,z-h,z+h
  else: yield f[0]*z,(f[0]-h)*(z-h),(f[0]+h)*(z+h)
for j,M in enumerate((S3,S4)):
 print('Supplement',j+3,M)
 n=0; certain=0; possible=0
 for i,row in enumerate(M):
  for r,(v,lo,hi) in enumerate(agefits(row)):
   t=ref(main[i][r]); eps=F(1,2000)
   sep=t+eps<lo or hi<t-eps
   n+=sep
   certain+=hi<1
   possible+=lo<1
   print(i,r, float(t),float(v),(float(lo),float(hi)), 'disjoint' if sep else 'overlap')
 print("Disjoint",n,"must below1",certain,"possibly below1",possible)
 assert (n,certain,possible)==[(12,10,11),(12,7,8)][j]
