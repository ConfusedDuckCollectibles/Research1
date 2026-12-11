from pathlib import Path
import csv
rows=[]
for cls,pre in [('6','d6'),('7','c7')]:
    for i in range(36):
        p=f'{pre}-{i:02}'
        v=Path(p+'.v').read_text().split()
        h=Path(p+'.h').read_text().split()
        assert v[9]==h[9]=='0'
        m=len(Path(p+'.vcommon').read_text().splitlines())
        assert m==int(v[1])-int(v[3])==int(h[1])-int(h[5])
        rows.append([cls,i,10172526,int(v[1]),int(h[1]),m,0])
with open('summary.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('class system projective_sections vertical_hits horizontal_hits hits_without_fiber survivors'.split())
    w.writerows(rows)
for cls in ['6','7']:
    tot=[sum(r[i] for r in rows if r[0]==cls) for i in range(2,7)]
    print('class',cls,'sections, vertical hits, horizontal hits, without fiber, surviving:',*tot)
