from math import exp,log,sqrt,isfinite
from itertools import product
def calc(z,w0,wa,Om,alpha,Ob,at=.25,late=True,Or=0.0):
 a=1/(1+z)
 f=a**4/(a**4+at**4) if late else a
 f1=4*f*(1-f) if late else a
 f2=16*f*(1-f)*(1-2*f) if late else a
 gt=1-alpha*f
 dm=(Om-Ob)/(1-alpha*(1/(1+at**4) if late else 1))
 de=1-dm-Ob-Or
 D=de*exp(-3*(w0+wa)*log(a)+3*wa*(a-1))
 w=w0+wa*(1-a); w1=-wa*a; w2=w1
 D1=-3*w*D; D2=(9*w*w-3*w1)*D
 E=dm+Ob+D+Or/a; E1=D1-Or/a
 K=(1+w)*D+dm*alpha*f; K1=w1*D+(1+w)*D1+dm*alpha*f1
 p_ratio=(K1/K-E1/E)/2
 V=((1-w)*D+dm*alpha*f)/2
 V1=((1-w)*D1-w1*D+dm*alpha*f1)/2
 V2=((1-w)*D2-2*w1*D1-w2*D+dm*alpha*f2)/2
 G=(-alpha*f1)/gt
 mu2=(V2-6*V1+9*V-dm*alpha*f2-p_ratio*(V1-3*V-dm*alpha*f1))/K
 B=2*G*G*E/(3*K)
 ksign=(100/299792.458)*sqrt(E/a)*sqrt(max(0,-mu2))
 return mu2,B,ksign,K,E
