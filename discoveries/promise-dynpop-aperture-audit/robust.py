import numpy as np,pandas as pd
from scipy.stats import binomtest
from fitsmini import read
A=pd.read_csv('matched.csv')
a=A[(A.r=='5')&(A.logM>10.5)&(A.qual>=2)&(A.r_ifu>=5)].copy()
g=a.pivot(index='id',columns='model',values=['f_j','f_p','logMtot_j','logMtot_p'])
print('N',len(g))
assert len(g)==18 and set(a.qual)=={3}
J=read('SDSSDR17_MaNGA_JAM.fits')
lookup={x.strip():i for i,x in enumerate(J[1][1]['plateifu'].astype('U'))}
for fixed,free in [(4,8),(5,9)]:
 x=g.f_j[free]-g.f_j[fixed]
 d=g.logMtot_j[free]-g.logMtot_j[fixed]
 same=abs(d)<.1
 ratios=np.array([float(J[free][1]['chi2_dof'][lookup[k]]/J[fixed][1]['chi2_dof'][lookup[k]]) for k in x.index])
 strict=same & (abs(ratios-1)<=.05)
 print('Close total and within 5% fit quality:',sum(strict),'median change', np.median(x[strict]))
 assert sum(strict)==(13 if free==8 else 11)
 assert sum(x>0)==18
 print(fixed,free, 'fg-fN',np.median(x),sum(x>0),binomtest(sum(x>0),len(x)).pvalue,'<=.1 T',sum(same),np.median(x[same]),sum(x[same]>0),'m_tot diff',np.median(d),np.median(abs(d)))
 ff=g.f_p[fixed]; print('ordered',sum((g.f_j[fixed]<ff)&(ff<g.f_j[free])), 'largest')
 print(pd.DataFrame({'diff':x,'tot':d,'fN':g.f_j[fixed],'fG':g.f_j[free], 'fP':ff}).sort_values('diff',ascending=False).head(6))
