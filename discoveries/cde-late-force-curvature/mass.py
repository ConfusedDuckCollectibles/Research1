import mpmath as m
m.mp.dps=52
from dataclasses import dataclass
@dataclass
class Model:
  w0: object; wa: object; om: object; alpha: object; ob: object; at: object; late: bool
  def __post_init__(self):
   self.dm=(self.om-self.ob)/self.g(0)
   self.de=1-self.ob-self.dm
  def a(self,x):return m.exp(x)
  def f(self,x):
   a=self.a(x)
   return a**4/(a**4+self.at**4) if self.late else a
  def g(self,x): return 1-self.alpha*self.f(x)
  def d(self,x): return self.dm*m.exp(-3*x)
  def D(self,x):return self.de*m.exp(-3*(1+self.w0+self.wa)*x+3*self.wa*(self.a(x)-1))
  def w(self,x):return self.w0+self.wa*(1-self.a(x))
  def H2(self,x):return (self.dm+self.ob)*m.exp(-3*x)+self.D(x)
  def v(self,x):return ((1-self.w(x))*self.D(x)+self.d(x)*(1-self.g(x)))/2
  def K(self,x):return (1+self.w(x))*self.D(x)+self.d(x)*(1-self.g(x))
  def p(self,x):return m.sqrt(3*self.K(x)/self.H2(x))
  def h(self,x):return m.diff(self.H2,x)/(2*self.H2(x))
  def T(self,x):return m.diff(self.p,x)+(3+self.h(x))*self.p(x)
  def direct(self,x):
   p=self.p(x); q=m.diff(self.p,x)/p; d=self.d(x)
   v=m.diff(self.v,x,2)-q*m.diff(self.v,x); g=m.diff(self.g,x,2)-q*m.diff(self.g,x)
   return 3*(v+d*g)/(self.H2(x)*p*p)
  def on_shell(self,x):
   P=self.p(x);hh=self.h(x)
   assert abs(m.diff(self.v,x)+self.d(x)*m.diff(self.g,x)+self.H2(x)*P*self.T(x)/3)<m.mpf('1e-27')
   return -(m.diff(self.T,x)+2*hh*self.T(x))/P+9*self.d(x)*m.diff(self.g,x)/(self.H2(x)*P*P)
  def summary(self,z):
   x=-m.log1p(z)
   k2=self.direct(x); alt=self.on_shell(x)
   assert abs(k2-alt)<m.mpf('1e-27')
   b=m.diff(self.g,x)/(self.g(x)*self.p(x))
   return float(2*b*b),float(k2),float(self.K(x))
  def vals(self,zz):return [self.summary(z) for z in zz]
if __name__ == "__main__":
 for label,data in [('full',('-.83','-.63','.295','.059','.049','.25',True)),('base',('-.83','-.62','.299','.057','.049','.25',True)),('linear',('-.88','-.41','.292','.064','.049','.25',False))]:
  model=Model(*[m.mpf(x) if isinstance(x,str) else x for x in data])
  zs=[.0,.05,.4,.6,.7,.75,.8,.85,.9,1.,1.25,1.5,2.,2.5,3.,3.5,4.,5,6,8,10]
  for z,y in zip(zs,model.vals(zs)):print(label,z,*y)
