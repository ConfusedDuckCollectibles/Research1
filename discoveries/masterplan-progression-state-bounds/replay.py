"""Reproduce an aggregate analysis of MASTERPLAN; no patient data."""
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from urllib.request import urlopen

BASE = "https://ars.els-cdn.com/content/image/1-s2.0-S1470204526005322-"
SOURCES = {
    "m1.pdf": ("mmc1.pdf", "dc1a7b603543e091bc0c0207a8c3a727e0c0fc4605b79f6bd27da10705f42e84"),
    "gr2.jpg": ("gr2_lrg.jpg", "d2e1932626c3fd745cc5474003fb888b41ae5219eb2c47922e55480a6218029a"),
    "gr3.jpg": ("gr3_lrg.jpg", "b2fa145f434b22b1671e80a228f9e2ab1dcd018ffbc796462f9760e1e6202aff"),
}

def main():
    folder = Path(sys.argv[1] if len(sys.argv) > 1 else "source-cache")
    folder.mkdir(parents=True, exist_ok=True)
    os.chdir(folder)
    for local, (remote, expected) in SOURCES.items():
        path = Path(local)
        if not path.exists():
            with urlopen(BASE + remote, timeout=60) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"Publisher bytes changed: {remote}")
            path.write_bytes(data)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Cached file mismatch: {path}")
    print("Publisher input hashes: OK")
    from bounds import output
    output()

    import numpy as np
    from digit import trace
    print("\nDigitized intervention-minus-control restricted mean months")
    print("settings        horizon   alive  alive progression-free  alive after progression")
    for settings in [(0, 0, 0), (15, -1, 1), (-15, 1, 1)]:
        curves = {(k, a): trace(k, a, *settings) for k in ("pfs", "os", "local") for a in ("I", "C")}
        for h in (12, 18):
            time = np.linspace(0, h, 24001)
            ys = {k: np.interp(time, *xy) for k, xy in curves.items()}
            po = ys["pfs", "I"] - ys["pfs", "C"]
            oo = ys["os", "I"] - ys["os", "C"]
            vals = [np.trapezoid(y, time) for y in (oo, po, oo - po)]
            print(f"{str(settings):14}   {h:2}     {vals[0]:+6.2f}         {vals[1]:+6.2f}                  {vals[2]:+6.2f}")
            if h == 12 and settings == (0, 0, 0):
                assert all(abs(ys["local", a][-1] - v) < .004 for a, v in [("I", .202), ("C", .520)])
                print(f"  12-month LRR CIF: {ys['local','I'][-1]*100:.2f}%, {ys['local','C'][-1]*100:.2f}%")
                print(f"  12-month 1 − KM PFS: {(1-ys['pfs','I'][-1])*100:.2f}%, {(1-ys['pfs','C'][-1])*100:.2f}%")

    if shutil.which("pdftotext"):
        source = subprocess.check_output(["pdftotext", "-layout", "m1.pdf", "-"], text=True)
        m = re.search(r"LRR\(ITT\)\s+_\s+Intervention\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)[^\n]*\n"
                      r"\s+_\s+Control\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", source)
        assert m and tuple(map(int, m.groups())) == (17,16,16,49,2,15,8,25)
        print("\nAppendix 4 competing-event totals: 16/49 vs 8/25 (verified)")
    else:
        print("\nAppendix 4 text extraction skipped (install Poppler to verify).")
    if shutil.which("tesseract"):
        from PIL import Image
        with Image.open("gr2.jpg") as image:
            image.crop((1312,1105,1450,1165)).save("figure2-control-month12.png")
        actual = subprocess.check_output(["tesseract", "figure2-control-month12.png", "stdout", "--psm", "7"], text=True, stderr=subprocess.DEVNULL)
        assert re.sub(r"\s+", "", actual) == "31(1)", actual
        print("Figure 2 control risk label at month 12: 31 (1), out of 25 allocated (OCR verified)")
    else:
        print("Figure 2 crop can be inspected at (1312,1105,1450,1165).")

if __name__ == "__main__":
    main()
