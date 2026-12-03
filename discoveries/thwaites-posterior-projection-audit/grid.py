import re,numpy as np,openpyxl
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import differential_evolution
from scipy.special import logsumexp
W=openpyxl.load_workbook('3_ESM.xlsx',read_only=True,data_only=True)
pdf=open('supp.txt').read()
E=[]
for i in range(1,6):
 S=W['Supplementary Table '+str(i) if i<5 else 'Sheet5']
 pars=lambda x: [tuple(map(float,re.findall(r'[0-9.]+',l)))[-7:] for l in x if isinstance(l,str) and re.match(r'\s*\d+ m yr',l)]
 a=pars(x[0] for x in S.values);b=pars(pdf.split(f'Supplementary Table {i}',2)[-1].split('Supplementary Table')[0].splitlines())
 if a!=b: print('sources differ',i,len(a),len(b));assert a==b
 E.append(a)
E=np.array(E);assert E.shape==(5,15,7)
axes=(np.arange(10,151,10),np.arange(7));scale=np.array([25.,25.,.92,18.3]);
center=np.array([379,567,12.84,145])
labs=['TEIS','TMT','thinning','speed']
for l in range(7):
 print('L',l,'models within individual sigma',np.sum(E[:4,:,l]<=scale[:,None],1),'simultaneous 2 sigma',np.sum(np.all(E[:4,:,l]<=2*scale[:,None],0)))
# Published points interpreted as endpoint residuals (their captions refer to observed central values).
# To reconstruct signed rough endpoints in a row, use the well-defined sign switch at each absolute-error minimum
# only for curves whose residual decreases then increases; when no increase is observed, keep the initial negative sign.
R=-E[:4].copy()
for j in range(4):
 for l in range(7):
  col=E[j,:,l]; bestidx=np.argmin(col)
  if bestidx<14:
   # Near minimum sign ambiguous. Try all crossing slots near the minimum as sensitivity, not uniquely known from absolute errors.
   R[j,bestidx+1:,l]=col[bestidx+1:]
grid=np.array(np.meshgrid(np.linspace(10,150,561),np.linspace(0,6,601),indexing='ij')).reshape((2,-1)).T
I=RegularGridInterpolator(axes,np.moveaxis(R,0,-1)); U=RegularGridInterpolator(axes,np.moveaxis(E[:4],0,-1)); X=I(grid)/scale; XU=U(grid)/scale
SLE=RegularGridInterpolator(axes,E[4])(grid)
for label,data in [('signed',X),('absolute',XU)]:
 f=(data**2).sum(1); fm=abs(data).max(1);k=f.argmin();m=fm.argmin()
 print(label,'min chisq',grid[k],f[k],'terms',data[k], 'SLE',SLE[k], 'minmax',grid[m],fm[m],data[m])
 print(label,'no zone',f[grid[:,1]==0].min(),'difference',f[grid[:,1]==0].min()-f[k], 'log likelihood ratio',(f[grid[:,1]==0].min()-f[k])/2)
 for j in range(4):
  ff=f-data[:,j]**2; k=ff.argmin(); wi=np.exp(-.5*(ff-ff.min()));print(label,'held',labs[j],grid[k],ff[k],data[k,j], 'SLE',float(SLE@wi/wi.sum()),'holdout abs exp',float(abs(data[:,j])@wi/wi.sum()))
 for rho in [-.25,0,.25,.5,.75]:
  C=np.full((4,4),rho)+np.eye(4)*(1-rho);score=np.einsum('ij,jk,ik->i',data,np.linalg.inv(C),data)
  wi=np.exp(-.5*(score-score.min()));k=score.argmin()
  print(label,'rho',rho,grid[k],score[k],"SLE",float(SLE@wi/wi.sum()),"ratio",(score[grid[:,1]==0].min()-score[k])/2)
 print('top among raw tested cells')
Q=np.sum(np.square(E[:4]/scale[:,None,None]),axis=0)
for f in np.argsort(Q.flatten())[:12]:
 j,k=np.unravel_index(f,Q.shape);print(axes[0][j],k,Q[j,k],E[:4,j,k].tolist(),E[4,j,k])
