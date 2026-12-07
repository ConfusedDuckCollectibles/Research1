from pathlib import Path
from math import sqrt
import argparse,csv, h5py, openpyxl
import numpy as np
from scipy.stats import linregress,t
from numpy.linalg import lstsq

def fit(x,y):
    z=x-x.mean()
    return z@y/(z@z)

def get():
    w=openpyxl.load_workbook(next(Path('main_data').glob('4*')),data_only=True,read_only=True).active
    D=np.array([r[:5] for r in list(w.values)[1:]],dtype=float)
    with h5py.File('main_data/1.nc','r') as h:
        x=h['year'][:]
        freq=np.column_stack((h['annual_WWE'][:],h['annual_WDE'][:]))
    assert np.array_equal(x,D[:,0]) and np.array_equal(x,np.arange(1979,2024))
    H=np.column_stack((D,freq))
    return H

def hac(x,y,lag):
    z=x-x.mean()
    s=fit(x,y)
    r=y-y.mean(axis=0)-z[:,None]*s
    g=z[:,None]*r
    a=g.T@g
    for l in range(1,lag+1):
        b=g[l:].T@g[:-l];a+=(1-l/(lag+1))*(b+b.T)
    return s,a/(z@z)**2*len(x)/(len(x)-2),r

def fieller(b,V,df):
    c=t.ppf(.975,df)**2
    num,den=b
    A=den**2-c*V[1,1]
    B=-2*(num*den-c*V[0,1]); C=num**2-c*V[0,0]
    if A<=0: return None
    return np.sort(np.roots([A,B,C]))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--csv',type=Path)
    args=p.parse_args()
    H=get(); x,pos,neg,dry,tot,wfreq,dfreq=H.T; wet=pos+neg; e=wet+dry
    if args.csv:
        with args.csv.open('w',newline='') as f:
            w=csv.writer(f,lineterminator='\n'); w.writerow(['year','wet_positive_gt','wet_negative_gt','dry_gt','total_gt','wet_days','dry_days'])
            w.writerows(H)
    print('year range',x[0],x[-1])
    V=np.column_stack((e,tot))
    for lab,y in [('Total',tot),('No wet or dry',tot-e),('Wet + dry',e),('Wet',wet),('Dry',dry),('Wet positive',pos),('Wet negative',neg)]:
        b=linregress(x,y); print(f'{lab}: slope={b.slope:.6f} P={b.pvalue:.8g}')
    print('combined share',fit(x,e)/fit(x,tot))
    print('first-to-last event change',e[-1]-e[0],'total change',tot[-1]-tot[0], 'share',(e[-1]-e[0])/(tot[-1]-tot[0]))
    for start in (1979,1985,1990,1995,2000):
        f=x>=start; b=fit(x[f],V[f])
        print('start',start,'slope event & total',b,'share',b[0]/b[1])
    leaves=[]
    for j in range(len(x)):
        keep=np.arange(len(x))!=j
        v=fit(x[keep],V[keep]); leaves.append((v[0]/v[1],int(x[j])))
    print('leave-one-year range', min(leaves),max(leaves))
    for lag in (0,2,4,6):
        b,S,R=hac(x,V,lag)
        assert np.allclose(b,lstsq(np.c_[np.ones(len(x)),x-x.mean()],V,rcond=None)[0][1])
        print('HAC lag',lag,'joint Fieller interval',fieller(b,S,len(x)-2))
    rng=np.random.default_rng(2134)
    z=x-x.mean(); b,S,R=hac(x,V,4)
    for L in (3,5,8):
        n=(len(x)+L-1)//L
        i=((rng.integers(len(x),size=(20000,n,1)) + np.arange(L))%len(x)).reshape(-1,n*L)[:,:len(x)]
        bs=b+np.einsum('y,byv->bv',z,R[i])/(z@z)
        print('paired residual bootstrap',L,'share',np.quantile(bs[:,0]/bs[:,1],[.025,.975]),
              'nonnegative denominators',sum(bs[:,1]>=0))
    for lab,y,n in [('wet',wet,wfreq),('dry',dry,dfreq)]:
        print(lab,'zero-frequency years',x[n==0],'nonzero contribution then',y[n==0])
        for size in (10,15):
            F0,F1=n[:size].mean(),n[-size:].mean()
            R0,R1=y[:size].sum()/sum(n[:size]),y[-size:].sum()/sum(n[-size:])
            dF=(F1-F0)*(R1+R0)/2
            dR=(R1-R0)*(F1+F0)/2
            assert np.isclose(dF+dR,y[-size:].mean()-y[:size].mean())
            print(lab,size,'freq',F0,F1,'rate',R0,R1,'freq component',dF,'rate component',dR)
    # OLS diagnostic if a 2024 value is added: use update to the old trend
    # numerator, not a forecast or possible climatic constraint.
    z0=x-x.mean()
    d=2024-x.mean()
    c=len(x)/(len(x)+1)*d
    gain=c/(z0@z0+c*d)
    for label,X in [('event',e),('total',tot)]:
        old=linregress(x,X); predicted=old.intercept+2024*old.slope
        print('2024 extension influence',label,'linear extrapolation',predicted,'slope per +100 Gt',100*gain)
    historical=[]
    for year,new in zip(x,V):
        k=fit(np.r_[x,2024],np.vstack((V,new)))
        historical.append((k[0]/k[1],int(year)))
    print('historical paired 2024 replacement range',min(historical),max(historical))

if __name__=='__main__':main()
