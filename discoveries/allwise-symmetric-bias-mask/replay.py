"""Figure 3 mask sensitivity for Lee et al. (arXiv:2608.06458v2).

Run: OPENBLAS_NUM_THREADS=1 python replay.py [mask.png]
With no argument the original figure is downloaded into memory, not redistributed.
"""
import hashlib
from io import BytesIO
import json
import sys
from urllib.request import urlopen

import numpy as np
from PIL import Image

URL = 'https://arxiv.org/html/2608.06458v2/paper/figure3.png'
HASH = 'c2808e189a2d9229cf66b6969daeb3550054a7273b881dad908918783f5cd1cd'

def unit(lon, lat):
    l, b = np.deg2rad([lon, lat])
    return np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])

def ring_grid(n):
    """Equal-area HEALPix RING pixel centers."""
    ll, zz = [], []
    for i in range(1, 4*n):
        if i < n:
            z, k, s = 1-i*i/(3*n*n), 4*i, 0.5
        elif i <= 3*n:
            z, k, s = (2*n-i)*2/(3*n), 4*n, 0.5*((i+n) % 2)
        else:
            j = 4*n-i
            z, k, s = -1+j*j/(3*n*n), 4*j, 0.5
        l = (2*np.pi*(np.arange(k)+s)/k+np.pi) % (2*np.pi)-np.pi
        ll.append(l)
        zz.append(np.full(k, z))
    return np.concatenate(ll), np.concatenate(zz)

def rect_grid(n):
    """Independent equal-area latitude-area/longitude product quadrature."""
    z = (np.arange(2*n)+0.5)/n-1
    l = (np.arange(4*n)+0.5)*np.pi/(2*n)-np.pi
    l, z = np.meshgrid(l, z)
    return l.ravel(), z.ravel()

def xyz_and_mask(l, z, image, dx=0, dy=0):
    t = np.arcsin(z)
    for _ in range(20):
        t -= (2*t+np.sin(2*t)-np.pi*z)/(2+2*np.cos(2*t))
    # Figure 3 is a longitude-left Mollweide map; white border is outside its ellipse.
    x = np.rint(2549.5+dx-2429.5*l/np.pi*np.cos(t)).astype(int)
    y = np.rint(1619.5+dy-1214.75*np.sin(t)).astype(int)
    r = np.sqrt(1-z*z)
    return np.c_[r*np.cos(l), r*np.sin(l), z], image[y, x] > 200

def partition(xyz):
    # Group every sky cell with its exact antipode, if present.
    x, y, z = xyz.T
    s = np.where(abs(z)>1e-12, np.sign(z),
                 np.where(abs(y)>1e-12, np.sign(y), np.sign(x)))
    _, i = np.unique(np.round(xyz*s[:, None], 10), axis=0, return_inverse=True)
    assert np.bincount(i).max() == 2
    return i

def evaluate(xyz, mask, shifts):
    X = np.c_[np.ones(len(xyz)), xyz]
    axes = X[mask]
    groups = partition(xyz)
    cmb = unit(264.14, 48.26)  # Lee et al. direction, native Galactic coordinates
    obs = [0.0185*unit(303.09, 2.47), 0.0154*unit(305.76, 5.58)]  # Table 2
    w1 = np.array([1., -.10, -.59])
    w0 = w1-(w1@cmb)*cmb
    fixed = np.array([-.04, 1., -.10, -.59])
    free = np.r_[-.04, w0]
    # Project the normal equations; one certificate suffices for each stated lower bound.
    s = X@np.linalg.solve(axes.T@axes, fixed)
    t = X@np.linalg.solve(axes.T@axes, free)
    dot = xyz@cmb
    lat = np.rad2deg(np.arcsin(np.clip(abs(xyz@unit(96.384, 29.811)),0,1)))
    q = 1-(.025/32.45)*lat
    linear = np.linalg.lstsq(axes, ((1+.007*dot)*q)[mask], rcond=None)[0]
    def grouped_l1(v):
        return float(np.abs(np.bincount(groups[mask], weights=v[mask])).sum())
    def max_change(arr, j):
        return float(np.sort(abs(arr))[-j:].sum()) if j else 0.
    rows = []
    for d in obs:
        a = s*(xyz@(d-.007*cmb))
        fixed_mu = float(a[mask].sum()/grouped_l1(s*(1+.007*dot)))
        mu_bounds = {}
        for j in shifts:
            num, den = [], []
            # Numerator is affine and denominator convex in kinematic amplitude.
            for mu in [0., .012]:
                a, b = t*(xyz@(d-mu*cmb)), t*(1+mu*dot)
                num.append(float(a[mask].sum())-max_change(a,j))
                den.append(grouped_l1(b)+max_change(b,j))
            mu_bounds[j] = min(num)/max(den)
        rows.append({'fixed_CMB_minimum':fixed_mu, 'vary_CMB_and_mask_minimum':mu_bounds})
    return {'support_fraction':float(mask.mean()), 'retained':int(mask.sum()),
            'published_latitude_trend_rescaled_max_deviation':float(max(abs(q[mask]/linear[0]-1))),
            'fitted_raw_amplitude_for_CMB_plus_published_trend':float(np.linalg.norm(linear[1:]/linear[0])),
            'raw_then_corrected':rows}

def main():
    source = open(sys.argv[1], 'rb').read() if len(sys.argv) > 1 else urlopen(URL, timeout=25).read()
    assert hashlib.sha256(source).hexdigest() == HASH
    image = np.asarray(Image.open(BytesIO(source)).convert('L'))
    assert image.shape == (3240, 5100)
    rows = {}
    for name, sky, dx, dy, changes in [
        ('HEALPix', ring_grid(64), 0, 0, [0,25,50,100,200,400]),
        ('HEALPix offset +1', ring_grid(64), 1, 1, [0]),
        ('HEALPix offset -1', ring_grid(64), -1, -1, [0]),
        ('product quadrature n=160', rect_grid(160), 0, 0, [0]),
        ('product quadrature n=280', rect_grid(280), 0, 0, [0]),
        ('product quadrature n=420', rect_grid(420), 0, 0, [0]),
    ]:
        rows[name] = evaluate(*xyz_and_mask(*sky, image, dx, dy), changes)
    assert all(v['raw_then_corrected'][0]['fixed_CMB_minimum'] > .138 for v in rows.values())
    assert all(v['raw_then_corrected'][1]['fixed_CMB_minimum'] > .12 for v in rows.values())
    assert all(v['published_latitude_trend_rescaled_max_deviation'] < .048 for v in rows.values())
    print(json.dumps(rows, indent=2))

if __name__ == '__main__':
    main()
