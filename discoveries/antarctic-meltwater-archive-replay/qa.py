"""Verify diagnostic against released Code.zip (no Earth Engine authentication)."""
import hashlib, zipfile
from collections import Counter
assert hashlib.sha256(open('Code.zip','rb').read()).hexdigest() == '10021fc8298f927c5913f9785a3af9d5450a5656f0f2ddfa7a48bf3cf66bbdb7'
with zipfile.ZipFile('Code.zip') as z:
 train=z.read('Code/code_1.txt').decode()
 product=z.read('Code/code_2.txt').decode()
assert 'qa.bitwiseAnd(1 << 10).eq(0)' in train
assert 'qa.bitwiseAnd(cloudMask).eq(0)' in train
assert 'function (image)' in product
stats=Counter()
for word in range(1<<16):
    expected=(word & 1024)==0
    actual=(word & int(expected))==0
    stats[expected,actual]+=1
assert stats=={(False,True):32768,(True,False):16384,(True,True):16384}
print('Synthetic 16-bit truth table',dict(stats))
assert '.map(maskWaterNDWI)' in product and '.map(maskWaterNDWI2)' in product
assert 'var maskWaterNDWI' not in product and 'function maskWaterNDWI' not in product
assert 'var maskwater=' in product and 'var maskwater2=' in product
print('Unbound NDWI callback names in released processing template')
