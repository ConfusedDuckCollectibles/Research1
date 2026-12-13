"""Summarize the sampled resonance diagnostic in a CSV."""
import csv,sys
import numpy as np
wr=csv.writer(sys.stdout,lineterminator='\n')
wr.writerow(('run','orbit_index','span_years','angle_min_deg','angle_max_deg','circular_mean_deg','unwrapped_range_turns'))
for s in sys.argv[1:]:
 d=np.load(s+'.npz')
 years=d['years'];p=d['log'][:,:,3]
 w=np.rad2deg((p+np.pi)%(2*np.pi)-np.pi)
 for i in range(w.shape[1]):
  stats=(w[:,i].min(),w[:,i].max(),np.rad2deg(np.angle(np.exp(1j*p[:,i]).mean())),
         np.ptp(np.unwrap(p[:,i]))/(2*np.pi))
  wr.writerow((s,i,int(abs(years[-1]-years[0])),*(f'{x:.6f}' for x in stats)))
