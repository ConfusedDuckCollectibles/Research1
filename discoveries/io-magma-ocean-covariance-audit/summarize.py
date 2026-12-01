"""Combine the author archive results; all input files are outputs of the replayers."""
import json, sys
def load(path):
 with open(path) as f: return json.load(f)
wet,dry=[load(f'late-{p}.json') for p in ['yes','no']]
unthinned=load('ocean-unthinned.json')
h=[d['block_diagnostics']['surface_libration_histogram'] for d in (wet,dry)]
def overlap(w):
 def normal(a):return [x/sum(a) for x in a]
 return sum(min(x,y) for x,y in zip(normal(h[0][w]),normal(h[1][w])))
result=dict(unthinned_ocean_depth=unthinned,
window_10000_through_49999= [{k:d['windows']['10000:50000'][k] for k in ('draws','importance_ess','surface_libration_m','gravity_libration_S22','window_thresholds')} for d in (wet,dry)],
scoring=[{k:d[k] for k in ('model','stride','draws_verified','nonfinite','original_max_abs_error','independent_max_cholesky_squared_error')} for d in (wet,dry)],
wet_late_windows={k:{'uncorrected_depth_tail_km':v['first_interface_depth_km']['base'][0],
  'adjusted_depth_tail_km':v['first_interface_depth_km']['corrected'][0], 'count_le_318':v['window_thresholds']['318']['count']} for k,v in wet['windows'].items()},
wet_block_diagnostic_km=wet['block_diagnostics']['depth_lower_0p135_percent_bootstrap_km'],
surface_libration_histogram_overlap_1m_bins={'base':overlap('base'),'corrected':overlap('corrected')})
json.dump(result,sys.stdout,indent=2);print()
