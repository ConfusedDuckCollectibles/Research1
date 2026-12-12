from fractions import Fraction as F
E={
'MACE5':(136,78,'2.15','1.78',76,57,'2.42','2.32'),
'CV death':(21,12,'.32','.27',10,6,'.30','.24'),
'Nonfatal stroke':(29,17,'.45','.39',20,15,'.63','.61'),
'Nonfatal MI':(46,27,'.72','.61',23,18,'.72','.73'),
'Coronary revascularization':(20,10,'.31','.23',4,3,'.12','.12'),
'HF event':(40,18,'.63','.41',26,19,'.82','.77'),
'All-cause death':(53,21,'.80','.48',22,10,'.67','.40'),
}
def one(nt,nw,rt,rw):
    r,s=F(rt),F(rw);u=F(1,200)
    t,w=100*nt/r,100*nw/s
    low=100*nt/(r+u)-100*nw/(s-u)
    high=100*nt/(r-u)-100*nw/(s+u)
    assert 0<low<=t-w<=high
    return t,w,t-w,low,high,100*(nt-nw)/(t-w),100*(nt-nw)/high,100*(nt-nw)/low
def fmt(a):return ' '.join(f'{float(x):.6f}' for x in a)
for endpoint, x in E.items():
    a=one(*x[:4]);b=one(*x[4:])
    print(endpoint,'counts',x[0]-x[1],x[4]-x[5],'active',fmt(a),'placebo',fmt(b),'diff',fmt([a[5]-b[5],a[6]-b[7],a[7]-b[6]]))
a=one(*E['MACE5'][:4]);b=one(*E['MACE5'][4:])
A=a[2]/a[0];B=b[2]/b[0]
mean_weight=(A+B)/2
DELTA_W=F("1.78")-F("2.32")
DELTA_O=a[5]-b[5]
RATE=(1-mean_weight)*DELTA_W+mean_weight*DELTA_O
COMPOSITION=(A-B)*((a[5]+b[5])/2-(F("1.78")+F("2.32"))/2)
print('weights, rate, composition',fmt([A,B,RATE,COMPOSITION]))
assert RATE+COMPOSITION==F("2.15")-F("2.42")
for x,y in [(F(136,3671)-F(76,1836),F(78,3671)-F(57,1836)),(F(40,3671)-F(26,1836),F(18,3671)-F(19,1836))]:
 print('patient differences per1000',fmt([1000*x,1000*y,1000*(x-y)]))
