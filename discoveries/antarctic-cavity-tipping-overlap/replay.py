"""Recover Figure 5 markers from the publisher's vector PDF, without rerunning UKESM."""
import hashlib
from pathlib import Path
from statistics import mean
import sys
import urllib.request

import fitz  # PyMuPDF

URL = "https://www.nature.com/articles/s41558-026-02809-4.pdf"


def get_pdf():
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).read_bytes()
    with urllib.request.urlopen(URL, timeout=25) as response:
        return response.read(20_000_000)


def main():
    pdf = get_pdf()
    print("PDF SHA-256:", hashlib.sha256(pdf).hexdigest())
    doc = fitz.open(stream=pdf, filetype="pdf")
    page = next(p for p in doc if "Global warming levels associated" in p.get_text())
    paths = page.get_drawings()
    # The published plotting code sets the linear x-axis to 1.5–7 C.
    axes = [a for d in paths if (a := d["rect"]).height < .003 and
            187.9 < a.width < 188 and 100 < a.x0 < 110 and a.y0 < 260]
    assert len(axes) >= 4
    x0, x1 = axes[0].x0, axes[0].x1
    def scale(x):
        return 1.5+(x-x0)*5.5/(x1-x0)

    points = {}
    for d in paths:
        color, r = d["fill"], d["rect"]
        if not color or len(d["items"]) != 8 or d["type"] != "fs":
            continue
        label = ("tip" if color[0] > .8 and color[1] < .2 else
                 "no tip" if .65 < color[0] < .68 else
                 "recovery" if color[2] > .99 and color[0] < .12 else None)
        if label:
            y = round((r.y0+r.y1)/2, 2)
            points.setdefault((label,y), []).append(scale((r.x0+r.x1)/2))

    for name, peak, event, recovery, expected in (
        ("Ross",116.92,78.70,97.81,(23,13,10,9)),
        ("Filchner–Ronne",232.95,194.72,213.83,(11,25,13,7)),
    ):
        red = points["tip",peak]
        grey = points["no tip",peak]
        tips = points["tip",event]
        falls = points["recovery",recovery]
        assert tuple(map(len,(red,grey,tips,falls))) == expected
        sample = sorted(set(red+grey))
        cuts = [0.0]+[(a+b)/2 for a,b in zip(sample,sample[1:])]+[8.]
        best = min(sum(x<=cut for x in red)+sum(x>cut for x in grey) for cut in cuts)
        assert best == (1 if name=="Ross" else 2)
        print(f"{name}: coolest tipping peak {min(red):.4f}; warmest untipped peak "
              f"{max(grey):.4f}; overlap {max(grey)-min(red):.4f}; "
              f"at least {best} visible errors for any peak-only threshold")
        print(f"  Mean tipping minus mean recovery {mean(tips)-mean(falls):.4f}; "
              f"coolest onset minus warmest recovery {min(tips)-max(falls):.4f}")
    pairs = ((185.609,212.123),(231.972,259.264))
    for name,(a,b) in zip(("Ross","Filchner–Ronne"),pairs):
        ordinary = (scale(a),scale(b))
        offset = 1.5450286133565283  # archive v1.0
        smaller = .048/.098         # conditional substitution, not an alternate calibrated model
        shifted = tuple(x-offset+smaller for x in ordinary)
        print(f"{name}: published danger-zone edges {ordinary[0]:.3f}, {ordinary[1]:.3f}; "
              f"conditional +{smaller:.3f} correction: {shifted[0]:.3f}, {shifted[1]:.3f}")


if __name__ == "__main__":
    main()
