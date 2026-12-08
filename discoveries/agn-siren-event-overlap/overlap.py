"""Compare event IDs in primary Table 1s, after GWOSC alias resolution."""
from html.parser import HTMLParser
from pathlib import Path
import re

class RowReader(HTMLParser):
    def __init__(self):
        super().__init__()
        self.in_cell=False
        self.first=False
        self.lines=[]
        self.parts=[]
    def handle_starttag(self, tag, attrs):
        if tag=="tr":
            self.first=True
        if tag=="td" and self.first:
            self.in_cell=True
            self.parts=[]
            self.first=False
    def handle_endtag(self, tag):
        if tag=="td" and self.in_cell:
            self.in_cell=False
            self.lines.append("".join(self.parts).strip())
    def handle_data(self, data):
        if self.in_cell:
            self.parts.append(data)

def events(path):
    t=RowReader()
    t.feed(Path(path).read_text())
    return set(re.findall(r"(?m)^(?:GW\d{6}(?:_\d{6})?|S\d{6}[a-z]+)", "\n".join(t.lines)))

alias = {
    'GW190412':'GW190412_053044',
    'S230922g':'GW230922_020344',
    'S231206cc':'GW231206_233901',
}
agn=events('agn.html')
bom=events('bom.html')
assert len(agn)==13,(len(agn),agn)
assert len(bom)==15,(len(bom),bom)
overlap=agn & {alias.get(name,name) for name in bom}
assert overlap==set(alias.values()),overlap
print('AGN:',len(agn),'Bom dark:',len(bom),'shared:',len(overlap),'unique between the two:',len(agn|{alias.get(name,name) for name in bom}))
for k,v in alias.items():
    print(k,'=',v)
