"""Check two field presentations agree after removing label choices."""
import re
import sys
from collections import Counter

def stats(path):
    by_card=Counter()
    u_sections=m_pairs=0
    bad=Counter()
    groups=Counter()
    text=open(path,encoding='utf-8').read().splitlines()
    assert text[-1]=='total isomorphism classes 56 eligible 19'
    for line in text[:-1]:
        if line.startswith('model '):
            size=int(line.split()[-1])
            by_card[size]+=1
        elif line.startswith('uniform summary '):
            m=re.fullmatch(r'uniform summary \d+ tested (\d+) best \d+ noncube high 0 cube high (\d+)(.*)',line)
            assert m, line
            n,b,_=m.groups()
            assert int(n)==10172526
            u_sections+=int(n)
            groups[size,'uniform']+=1
            bad[size,'uniform']+=int(b)
        elif line.startswith('mixed summary '):
            m=re.fullmatch(r'mixed summary reps (\d+) pairs (\d+) disjoint (\d+) best \d+ surviving high 0 repeated-rational-zero high (\d+)(.*)',line)
            assert m, line
            _,n,d,b,_=m.groups()
            m_pairs+=int(n)
            assert int(n)>int(d)
            groups[size,'mixed']+=1
            bad[size,'mixed']+=int(b)
        else:
            raise AssertionError(line)
    assert sum(by_card.values())==19
    return by_card,groups,bad,u_sections,m_pairs

a,b=[stats(p) for p in sys.argv[1:]]
assert a==b
by_card,g,bad,uni,mix=a
print('elliptic classes by point count:', ' '.join(f'{n}:{by_card[n]}' for n in sorted(by_card)))
print('normalized uniform sections:',uni)
print('ordered mixed section pairs:',mix)
print('rejected 85–96 scores:',sum(v for (n,k),v in bad.items() if k=='uniform'),'uniform cubes,',sum(v for (n,k),v in bad.items() if k=='mixed'),'mixed repeated rational zeros')
print('no surviving 85–96 scores in either field presentation')
