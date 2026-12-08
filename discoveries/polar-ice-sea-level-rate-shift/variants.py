from common import *
def load_second_noaa(name):
 a=list(csv.DictReader(l for l in open(name)if not l.startswith('#')))
 t=[];y=[]
 for row in a:
  v=[float(x) for k,x in row.items() if k!='year' and x and np.isfinite(float(x))]
  if v:t.append(float(row['year']));y.append(np.mean(v))
 return t,y
Y['CU newer']=np.interp(t,*np.loadtxt('cu2.txt').T)
Y['NOAA all altimeter 66']=np.interp(t,*load_second_noaa('noaa_all.csv'))
for k in ['CU','NOAA','CU newer','NOAA all altimeter 66']:
 v=Y[k]; rr=v-Y['polar']
 print(k,'ratio q,h',fit('q',Y['polar'])[0][2]/fit('q',v)[0][2],fit('h',Y['polar'])[0][2]/fit('h',v)[0][2],'fixed 2012 residual step',fit('h',rr)[0][2])
# second implementation for estimates: eliminate constant and linear via explicit moment projection, not lstsq.
def cov(x,y):return np.mean((x-np.mean(x))*(y-np.mean(y)))
def slope(x,v,z):
 return (cov(z,v)-cov(z,x)*cov(v,x)/cov(x,x))/(cov(z,z)-cov(z,x)**2/cov(x,x))
for v in ['CU','NOAA','polar','polar_DYN','polar_SMB','CU_res','NOAA_res']:
 for mode in ['h','q']:
  x=t-2012; y=Y[v]; z=np.maximum(x,0) if mode=='h' else .5*x*x
  err=abs(slope(x,y,z)-fit(mode,y)[0][2]); assert err < 1e-11
print('partial-moment projections match all selected least-squares coefficients')
