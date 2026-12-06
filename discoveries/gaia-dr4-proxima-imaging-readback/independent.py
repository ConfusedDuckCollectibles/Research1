"""Independent circular propagation using two time-stamped Gaia figure anchors."""
import math, cmath
p=2106.231
j=lambda a:51544.5+(a-2000)*365.25
t1,t2=j(2017.5),j(2027.5)
rad=lambda t:2*math.pi*(t-t1)/p
v1=complex(-.1780,-.3487); v2=complex(-1.1884,.1161)
B=(v2-v1*math.cos(rad(t2)))/math.sin(rad(t2))
v=lambda t:v1*math.cos(rad(t))+B*math.sin(rad(t))
for t,pa,s in ((58222,157.13,1.104),(58227,158.19,1.068),(58244,159.36,1.092),(58257,160.83,1.087),(58288,164.47,1.079)):
 x=v(t); obs=cmath.rect(s,math.radians(pa))
 print(t,round(x.imag,6),round(x.real,6),round(abs(x-obs),6))
 assert 1.92 < abs(x-obs) < 2.08
