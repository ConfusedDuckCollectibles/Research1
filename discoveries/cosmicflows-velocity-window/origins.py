from window import *
for si,name in enumerate(('uncorrected','mock-corrected')):
 cumulative=ext[si]
 shell=np.diff(np.r_[0,cumulative*Radii**3])/np.diff(np.r_[0,Radii**3])
 for shift in (-1,0):
  a=shell[1+shift:15+shift]
  print(name,'shell shift',shift,'rms',np.sqrt(np.mean((Y-a)**2)), 'max',np.max(abs(Y-a)))
 print(name,'cumulative rms',np.sqrt(np.mean((Y-cumulative[1:])**2)))
 print('r,source cumulative, reconstructed shell, downstream',np.c_[Radii[1:],cumulative[1:],shell[1:],Y].round(1))
