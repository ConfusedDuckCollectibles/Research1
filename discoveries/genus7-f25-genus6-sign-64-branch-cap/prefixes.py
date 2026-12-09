"""Recover the degree-two/three elementary coefficients from exact point counts."""
from fractions import Fraction
from screen import numerator
import sys
s1=-38
pairs=set()
for line in open(sys.argv[1]):
 p,_,_=line.partition(';')
 N1,N2,N3,z1,z2,z3=map(int,p.split())
 assert N1==64
 s2,s3=626-N2,15626-N3
 c2=Fraction(-s2-38*s1,2)
 c3=Fraction(-s3-38*s2-c2*s1,3)
 p2=c2-numerator((1,-22,0,0,0,0,0))[2]
 p3=c3-numerator((1,-22,p2,0,0,0,0))[3]
 assert p2.denominator==p3.denominator==1
 if p2 % 3 != 29 % 3 or p3 % 3 != -25 % 3:continue
 if not (0<=p2<=10*Fraction(22,5)**2 and 0<=-p3<=10*Fraction(22,5)**3):continue
 pairs.add((int(p2),int(p3)))
for a,b in sorted(pairs):print(a,b)
