from itertools import product
reports=[
    (136,78,215,178,76,57,242,232),
    (21,12,32,27,10,6,30,24),
    (29,17,45,39,20,15,63,61),
    (46,27,72,61,23,18,72,73),
    (20,10,31,23,4,3,12,12),
    (40,18,63,41,26,19,82,77),
    (53,21,80,48,22,10,67,40),
]
for a,b,r,s,c,d,p,q in reports:
    delta=[]
    for i,j,k,l in product((-0.5, +0.5),repeat=4):
        # Express implied follow-up in 100-yr units; then the inverse of each
        # quoted arm rate can be differenced without any unit conversion.
        x=a/((r+i)/100)-b/((s+j)/100)
        y=c/((p+k)/100)-d/((q+l)/100)
        delta.append((a-b)/x-(c-d)/y)
    print(f'{min(delta):.6f} {max(delta):.6f}')
assert 1000*((136-78)/3671-(76-57)/1836)>5.45
