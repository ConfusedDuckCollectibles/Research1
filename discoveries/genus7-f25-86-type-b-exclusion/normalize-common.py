from pathlib import Path
import sys
def mul(x,y):
    a,b=x%5,x//5;c,d=y%5,y//5
    return (a*c+2*b*d)%5+5*((a*d+b*c)%5)
iv=[0]+[next(y for y in range(1,25) if mul(x,y)==1) for x in range(1,25)]
def norm(a,b,s):
    e=[a%25,a//25%25,a//625,b%25,b//25%25,b//625]
    t=iv[next(d for d in e if d)]
    return tuple(mul(x,t) for x in e)+(s,)
stem=sys.argv[1]
def parse(post):
    return [norm(*map(int,x.split())) for x in Path(f'{stem}.{post}').read_text().splitlines()]
x,y=parse('vcommon'),parse('hcommon')
assert len(set(x))==len(x) and len(set(y))==len(y)
assert set(x)==set(y)
assert all(a[-1]==1 for a in x)
