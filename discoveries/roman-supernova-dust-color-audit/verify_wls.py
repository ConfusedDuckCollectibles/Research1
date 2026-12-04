#!/usr/bin/env python3
"""Independent check: PyMuPDF vector paths and NumPy QR/SVD least squares."""
import sys
import tarfile

import fitz
import numpy as np

RGB = {(31,119,180): "data", (255,127,14): "none", (44,160,44): "max",
       (214,39,40): "second", (148,103,189): "min"}
FIGURES = [
    ("ROMAN_all_compare_c_vs_z.pdf", .25, [5.5, 18.3, 8.1, 5.5]),
    ("DES_mult_compare_c_vs_z.pdf", .15, [1.8, 2.2, 8.5]),
]
with tarfile.open(sys.argv[1]) as archive:
    for name, first_z, targets in FIGURES:
        member = next(m for m in archive.getmembers() if m.isfile() and m.name.rsplit("/",1)[-1]==name)
        doc = fitz.open(stream=archive.extractfile(member).read(), filetype="pdf")
        groups = {}
        for draw in doc[0].get_drawings():
            label = RGB.get(tuple(round(255*c) for c in (draw["color"] or [])))
            if not label or len(draw["items"]) != 1 or draw["items"][0][0] != "l":
                continue
            box = draw["rect"]
            if box.width < 1e-3 and box.height > 1:
                groups.setdefault(label, []).append((box.x0, (box.y0+box.y1)/2, box.height/2))
        xs, y, sigma = np.asarray(sorted(groups["data"])).T
        z = first_z + .1 * np.arange(len(xs))
        base = np.column_stack((np.ones(len(z)), z))
        def loss(target, template, ncols):
            residual = (target-template)/sigma
            X = base[:, :ncols]/sigma[:, None]
            q,_ = np.linalg.qr(X)
            e = residual - q @ (q.T @ residual)
            return np.dot(e,e)
        results = []
        models = {}
        for key in ("none","max","second","min"):
            if key not in groups:
                continue
            pairs = sorted(groups[key])
            centers = [next(v for x,v,_ in pairs if abs(x-xi)<.001) for xi in xs]
            models[key] = np.asarray(centers)
            results.append(round(float(loss(y, models[key], 1)), 1))
        assert results == targets, results
        a,b = [float(loss(models["max"], models["none"], k)) for k in (1,2)]
        print(name, results, "max expected separation squared:", a,b)
        if first_z == .25:
            assert np.allclose([a,b],[13.15235,0.50435],atol=3e-4)
