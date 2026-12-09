"""Optional source extraction: python3 extract_trace.py NEJMoa2609127.pdf."""
import sys
import fitz

page = fitz.open(sys.argv[1])[7]
drawings = page.get_drawings()
path, = [d for d in drawings if len(d['items'])==49 and d['rect'].y0<350
         and d['rect'].y1>425 and d['rect'].x0<170 and d['rect'].x1>440]
x = 410.8
lines = [i[1:] for i in path['items'] if i[0]=='l']
flat, = [a.y for a,b in lines if a.x<x<b.x and abs(a.y-b.y)<0.001]
ticks = []
for d in drawings:
    for i in d['items']:
        if i[0]!='l':
            continue
        a,b = i[1:]
        if 165.45<a.x<165.52 and 162.18<b.x<162.28 and abs(a.y-b.y)<0.001 and 305<a.y<430:
            ticks.append(a.y)
assert len(ticks)==7
span = max(ticks)-min(ticks)
zero = lines[0][0].y
p = 0.12*(zero-flat)/span
print(f'inset trace probability at x={x}: {p:.8f}')
assert p>0.104
