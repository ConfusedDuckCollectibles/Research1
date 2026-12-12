#!/usr/bin/env python3
"""Replay the aggregate-plot audit with PyMuPDF and NumPy."""
import hashlib
from itertools import product
import sys
import fitz
import numpy as np

EXPECTED = '83160aa79ca1cc1843cb672ce44b6752fec09c395b214ca72126e1324f128c3a'
path = sys.argv[1]
with open(path, 'rb') as f:
    assert hashlib.sha256(f.read()).hexdigest() == EXPECTED
doc = fitz.open(path)

def pixels(page):
    img = fitz.Pixmap(doc, doc[page].get_images()[0][0])
    return np.frombuffer(img.samples, dtype=np.uint8).reshape(img.height, img.width, 3)

def trace(img, xmin, xmax, anchors, color):
    rows = []
    for x in range(xmin, xmax):
        pixel = img[:, x, :]
        pure = (pixel[:, color] == 255) & (pixel[:, 1] == 0) & (pixel[:, 2-color] == 0)
        near = abs(np.arange(len(pixel)) - np.interp(x, *anchors)) < 20
        candidates = np.flatnonzero(pure & near)
        if candidates.size:
            rows.append((x, np.median(candidates)))
    return np.array(rows).T

def integrate_survival(color):
    x, y = trace(pixels(42), 132, 519,
                 ([132,199,265,332,399,466,519], [181,192,210,237,270,312,359]), color)
    t = np.arange(0, 25.001, .005)
    s = 1 - (np.interp(132 + t*400/30, x, y) - 181)*.6/183
    cumulative = np.r_[0, np.cumsum((s[1:] + s[:-1])*.0025)]
    return np.interp([5, 10, 15, 20, 25], t, cumulative)

def cumulative_event_rate(color):
    x, y = trace(pixels(43), 129, 455,
                 ([129,184,240,295,350,405,455], ([184,214,246,281,321,361,402] if color == 0 else
                                                       [184,227,270,312,354,395,436])), color)
    t = np.array([20., 25.])
    return (np.interp(129 + t*331/30, x, y) - 184)*1.2/231/t

def new_event_rate(rate, exposure):
    return np.diff(rate*exposure)[0]/np.diff(exposure)[0]

red, blue = (integrate_survival(c) for c in (0, 2))
print('digitized RMST at [5,10,15,20,25]:', red, blue)
print('20-year RMST difference:', red[3]-blue[3])
assert abs(red[3]-17.67) < .02 and abs(blue[3]-17.44) < .02
assert abs(blue[3]-17.34) > .07
T, P = (cumulative_event_rate(c) for c in (0, 2))
print('cumulative rates per 1,000 years at [20,25]:', 1000*T, 1000*P)
print('cumulative ratios:', T/P)
eT = new_event_rate(T, np.array([17.67, 20.79]))
eP = new_event_rate(P, np.array([17.44, 20.46]))
print('years 20–25 rates and ratio:', 1000*eT, 1000*eP, eT/eP)
assert 1.01 < eT/eP < 1.04

# Separate reconstruction: read only the blue curve, then use printed cumulative
# ratios with +/- 0.005 rounding, wide pixel read-off and all plausible typo repairs.
for t20, p20 in ((17.67, 17.44), (17.67, 17.34), (17.57, 17.34)):
    ratios = []
    for r20,r25,a,b,t0,t1,p0,p1 in product(
        (.805,.815), (.835,.845), (.873/20,.886/20), (1.089/25,1.102/25),
        (t20-.005,t20+.005), (20.785,20.795), (p20-.005,p20+.005), (20.455,20.465)):
        tr = new_event_rate(np.array([r20*a,r25*b]), np.array([t0,t1]))
        pr = new_event_rate(np.array([a,b]), np.array([p0,p1]))
        assert tr>0 and pr>0
        ratios.append(tr/pr)
    print('20-year RMST setting:', t20, p20, 'sensitivity:', min(ratios),max(ratios))
    assert .93 < min(ratios) < .95 and 1.08 < max(ratios) < 1.11
