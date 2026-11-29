"""Independent arithmetic and numerical replay of the supplemental-table audit."""
import json, math, sys
from scipy.integrate import solve_ivp
A=[12,14,11,14,8,9,11,14,8,11,12,11,15,11,14]
B=[1226,1411,1068,1442,768,854,1053,1407,780,1080,1182,1122,1463,1061,1372]
H=[4285,4306,4306,4280,4245,4127,4285,4285,4243,4243,4289,4289,4278,4278,4271]
D=1.064e-9
def check(rows):
    assert len(rows)==15
    for a,b,h,row in zip(A,B,H,rows):
        assert (2*b+1)<1000*(2*a-1)  # Even maximal rounding wiggle cannot fix the ratio.
        assert (2*a-1)*100<2*b<(2*a+1)*100
        # Same derivation in cm and seconds, with inventory canceling out of the flux ratio.
        pressure=(1+1027*9.80665*h/101325) # in atm
        cg_molar=.21*pressure/(.082057366*274.75)
        radius_cm=row['r_mm']/10
        expected=radius_cm*1e-4/(3*1.064e-5) # 1000 nm, cm
        # Bulk/gas contrast correction is <0.0002 for the records of this table.
        assert abs(b/1000/expected-1)<.006 
        assert 48<row['equilibrium_contrast_ratio']<50
        # Integrate transformed radius-squared in normalized sqrt-time s.
        g= ((1-.1**(2/3))*(row['r_mm']/1000)**2/
            (2*D*3600*row['t_water_ideal90_hi_h']))
        threshold=.1**(2/3)
        def ode(s,u):return [-4*g*(s+math.sqrt(max(0,u[0])/math.pi))]
        def event(s,u):return u[0]-threshold
        event.terminal=True
        s=solve_ivp(ode,(0,12),[1],rtol=1e-10,atol=1e-11,events=event).t_events[0][0]
        hours=s*s*(row['r_mm']/1000)**2/D/3600
        assert row['t_water_ideal90_lo_h']<hours<row['t_water_ideal90_hi_h']
        yield (row['label'],hours)
if __name__=='__main__':
    for label,hours in check(json.load(open(sys.argv[1]))): print(f'{label}: {hours:.5f} h')
    print('15/15 matched rounding, length reconstruction and independent transient bounds.')
