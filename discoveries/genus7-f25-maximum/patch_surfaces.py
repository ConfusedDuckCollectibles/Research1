from pathlib import Path
def patch(p,subs):
    p=Path(p)
    s=p.read_text()
    for a,b in subs:
        assert s.count(a)==1,(p,a,s.count(a))
        s=s.replace(a,b)
    p.write_text(s)
patch('d8.py',[('(12,30,[(-2,-1),(-1,-1),(1,-1)])]','(12,30,[(-2,-1),(-1,-1),(1,-1)]),(6,10,[(1,1)]),(6,10,[(2,-1)])]')])
for p in ['quick.cpp','packed.cpp']:
    patch(p,[('cnt==470','cnt==468'),('cnt>=465&&cnt<=469','cnt>=463&&cnt<=467'),
             ('typ<=2?4:7','typ<=2?4:typ<=4?7:3'),('typ<=2?7:9','typ<=2?7:typ<=4?9:5')])

