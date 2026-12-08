"""Backward exponential integrals independently verify frequency-domain ablation."""
from measure import *
from scipy.signal import lfilter
def tfilt(t,y,w):
 h=t[1]-t[0]
 z=np.asarray(y,dtype=complex).copy()
 k=t<t[0]+50
 z[k]*=(1-np.cos(np.pi*np.arange(k.sum())/k.sum()))/2
 for u in w:
  v=1j*np.conj(u)
  e=np.exp(v*h)
  c1=(e*(v*h-1)+1)/(v*v*h)
  c0=np.expm1(v*h)/v-c1
  # Backward integral on each interval for linearly interpolated z.
  rhs=c0*z[:-1]+c1*z[1:]
  j=lfilter([1],[1,-e],rhs[::-1])[::-1]
  z[:-1]+=2*u.imag*j
 return z
def main():
 ap=argparse.ArgumentParser();ap.add_argument('paths',nargs='+');ap.add_argument('--dt',type=float,default=.05);ap.add_argument('--pad',type=int,default=4);ap.add_argument('--three',action='store_true');a=ap.parse_args()
 print('path spin dt pad halfwidth cut rel_omitted_L2 f_fft f_omit f_time_domain f_10pct relative_future_t0 rel_fft_error rel_perturb f_phase_plus_18deg')
 for path in a.paths:
  x,t,h,N=read(path,a.dt)
  if a.three:
   p=np.asarray([qnm.modes_cache(s=-2,l=2,m=2,n=n)(a=x)[0] for n in range(3)])
   w=np.r_[p,-p.conjugate()]
   N=h
  else:w=modes(round(x,9),6,2)
  lag=tau(0,w)
  k=np.abs(t)<=7.5
  def it(z):
   return CubicSpline(t,tfilt(t,z,w))
  f,Y,_=filt(t,N,w,a.pad)
  fft_r=ifft(Y*np.exp(-1j*f*lag))[:len(t)]
  full=it(N)
  fv=full(t[k]-lag);nv=np.linalg.norm(fv)
  v,d=full(-lag),full(-lag,1);f0=(1j*d/v).real
  qfft=instant(fft_r,t)[np.argmin(abs(t))]
  err=np.linalg.norm(fft_r[k]-fv)/nv
  for half in [1,2,4]:
   for cut in [5,10,20,30]:
    u=np.clip((t-cut+half)/(2*half),0,1)
    future=it(N*u*u*(3-2*u))
    y,dy=future(-lag),future(-lag,1)
    o=lambda p:(1j*(d+p*dy)/(v+p*y)).real
    amp=np.linalg.norm(future(t[k]-lag))/nv
    print(path,f'{x:.4f}',a.dt,a.pad,half,cut, *(f'{j:.6f}' for j in (amp,qfft,o(-1),f0,o(.1),abs(y/v),err,.1*amp,o(np.expm1(1j*np.pi/10)))),flush=True)
if __name__=='__main__':main()
