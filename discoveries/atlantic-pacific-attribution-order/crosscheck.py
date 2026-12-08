"""Independent fixed-integer replay of the four-cell attribution."""
from csv import DictReader
from pathlib import Path
from decimal import Decimal
from fractions import Fraction
expected={(1,2023):(299,75,-1,112),(1,2024):(376,198,-44,89),
          (2,2023):(125,201,55,-38),(2,2024):(160,338,88,-89)}
with Path(__file__).with_name('means.csv').open() as fp:
 for r in DictReader(fp):
    t=[int(Decimal(r[f'{k}_mean'])*1000)for k in 'HPAB']
    h,p,a,b=t
    i=(1 if r['model']=='CM2.1' else 2,int(r['year']))
    # Linear values measured in 0.0005 degrees. Interaction and rank gap in
    # 0.001 degrees. Completely determined by the four experiment means.
    z=(-h-p+a+b,-h+p-a+b,h-p-a+b,a-p)
    assert z==expected[i],(i,z)
    assert Fraction(z[0],2)+Fraction(z[1],2)==b-h
print('All symmetric contributions, interaction terms and ranks agree with the integer replay.')
