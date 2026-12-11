from itertools import product
from mpmath import iv
iv.dps=25
def interval(lo,hi=None):
 return iv.mpf([str(lo),str(lo if hi is None else hi)])
def params_for(z,w0,wa,Om,alpha,Ob,Or):
 a=1/(1+interval(z)); t=interval(".25")
 f=a**4/(a**4+t**4)
 f1=4*f*(1-f); f2=16*f*(1-f)*(1-2*f)
 g=1-alpha*f
 dm=(Om-Ob)/(1-alpha/(1+t**4))
 de=1-dm-Ob-Or
 w=w0+wa*(1-a); w1=-wa*a
 D=de*iv.exp(-3*(w0+wa)*iv.ln(a)+3*wa*(a-1))
 D1=-3*w*D; D2=(9*w**2-3*w1)*D
 E=dm+Ob+D+Or/a; E1=D1-Or/a
 K=(1+w)*D+dm*alpha*f
 K1=w1*D+(1+w)*D1+dm*alpha*f1
 p_ratio=(K1/K-E1/E)/2
 K2=w1*D+2*w1*D1+(1+w)*D2+dm*alpha*f2
 gN=-alpha*f1
 mu2=(-K2/2+iv.mpf("4.5")*K+3*dm*gN+p_ratio*(K1+3*K)/2)/K
 B=2*(gN/g)**2*E/(3*K)
 return mu2,B,K
def range_box(bounds,z):
 from decimal import Decimal
 def split(x,y,n):
  x,y=Decimal(x),Decimal(y)
  a=[x+(y-x)*j/n for j in range(n+1)]
  return [interval(l,h) for l,h in zip(a,a[1:])]
 vals=[[],[],[]]
 for b in product(*[split(*x) for x in bounds]):
  for row,v in zip(vals,params_for(z,*b)):row.append((float(v.a),float(v.b)))
 return [(min(x[0] for x in s),max(x[1] for x in s)) for s in vals]
if __name__ == "__main__":
 common=[(".047",".051",3),("0",".00011",1)]
 for label, b in [("late +FS",[("-.835","-.825",5),("-.635","-.625",5),(".2945",".2955",3),(".0585",".0595",3)]),("late no FS",[("-.835","-.825",5),("-.625","-.615",5),(".2985",".2995",3),(".0565",".0575",3)])]:
  for z in (".75","3.5"):
   out=range_box(b+common,z)
   print(label,z,out,flush=True)
   assert out[2][0]>0
   if z==".75":assert out[0][1]<0
