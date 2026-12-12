import numpy as np
p='theory.py'
s=open(p).read().replace("H0=67.36,ombh2=.02237,omch2=.1200,mnu=.06,tau=.0544","cosmomc_theta=1.040727759e-02,ombh2=.02248927912,omch2=.1194830705,mnu=.06,tau=.05719987087").replace("As=2.1005e-9,ns=.9649","As=np.exp(3.050789144)/1e10,ns=.9700695084")
open('theory_alt.py','w').write(s)
