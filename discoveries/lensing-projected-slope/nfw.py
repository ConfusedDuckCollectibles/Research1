import numpy as np
from scipy.integrate import quad
G=4.300917270036279e-6
H0=70.2; Om=.272
def morph(x):
  x=np.asarray(x,dtype=float)
  y=np.zeros_like(x)
  l=x<1; h=x>1; m=~(l|h)
  y[l]=np.arccosh(1/x[l])/np.sqrt(1-x[l]**2)
  y[h]=np.arccos(1/x[h])/np.sqrt(x[h]**2-1)
  y[m]=1
  with np.errstate(divide='ignore',invalid='ignore'):
   sd=(1-y)/(x**2-1)
  sd=np.where(m,1/3,sd)
  L=np.log(2/x); g=np.where(x<1e-4,x*x*(L/2-1/4),np.log(x/2)+y); return g,sd
def lens(M,c,R,z,weighted=False):
  rho=3*(H0/1000)**2*(Om*(1+z)**3+1-Om)/(8*np.pi*G)
  rs=(3*M/(4*np.pi*200*rho))**(1/3)/c
  x=R/rs
  g,sd=morph(x)
  lg=np.log10(M*g/(np.log1p(c)-c/(1+c)))
  def f(t):return np.log(morph(x*np.exp(t))[1])
  a=1e-3
  gamma=(f(-2*a)-8*f(-a)+8*f(a)-f(2*a))/(12*a)
  return lg,np.where(weighted,x*x*sd/g-2,gamma)
D=[('A',8.68,2.17,.091,.123,7.48,-.85),('H T',10.23,2.31,.701,.243,9.53,-1.26),('H dark',9.80,2.50,1,.222,9.74,-1.84),('H luminous',9.50,1.70,1,.222,9.09,-1.43)]
if __name__=='__main__':
 for lab,m,c,r,z,M,s in D:
  u,v=lens(10**m,10**c,r,z)
  print(lab,'M2D/gamma',float(u),float(v),'table',M,s)
