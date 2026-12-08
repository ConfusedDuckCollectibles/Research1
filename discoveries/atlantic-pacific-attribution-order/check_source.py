"""Independent point-estimate replay directly from the article supplement."""
from pathlib import Path
import hashlib, re, subprocess, sys
pdf = Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest() == (
    '098a5d963f92a218a46f34d251e0011ae4ee352dbe90797f8c263cf765c193a0')
pages = subprocess.check_output(['pdftotext','-layout',str(pdf),'-']).decode().split('\f')
tab = next(p for p in pages if 'Supplementary Table 1' in p)
m, n = tab[tab.rindex('GFDL CM2.1'):].split('MIROC6')
for label, s in [('CM2.1',m),('MIROC6',n)]:
    rows = []
    reported = []
    for line in s.splitlines():
        columns = re.split(r'\s{2,}',line.strip())
        if len(columns)<3:
            continue
        vals = [re.match(r'0\.\d{3}',z) for z in columns[-2:]]
        if not all(vals):
            continue
        f = [int(z.group().replace('.','')) for z in vals]
        if '±' in line:
            rows.append(f)
        elif 'pm' in line:
            reported.append(f)
    assert len(rows)==4 and len(reported)==3,(rows,reported)
    for j in range(2):
        h,b,p,a = [r[j] for r in rows]
        published = reported[0][j]-reported[2][j]
        factorial = b+h-p-a
        assert abs(published-factorial)<=1
        print(label,2023+j, 'interaction (m°C), means & explicit difference rows',
              factorial, published)
