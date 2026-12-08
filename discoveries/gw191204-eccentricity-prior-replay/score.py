import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import re
import h5py
import numpy as np

REC="https://zenodo.org/api/records/24746753/files/IMRESIGMAHMv1-parameter-estimation-samples.zip/content"
FIG="https://arxiv.org/html/2612.06852v1/GW191204_17-ESIGMAHM-ecc_posterior-different_priors.svg"
TOTAL=1698132940
EVENT="GW191204_171526"
D={
    "eccentric":"b2d60930a8310ba1319b43e0bf2c969b59f2841937c6fad77b45e4422ca41314",
    "circular":"d2d60f61cbf08feef24e2bab529d827a7a39eb2390061ead186f5bbf11fbbabc",
    "svg":"76c86fcd486943fb8de98a4821b3919533be85fef1c126324c2129a48d064d91",
}
def check(path,d):
    assert sha256(path.read_bytes()).hexdigest()==D[d],f"Upload/version mismatch: {path}"
def ranged(a,b):
    url=REC if b==TOTAL-1 else REC+"?part="+str(a)
    with TemporaryDirectory() as tmp:
        h=Path(tmp)/"headers"
        out=Path(tmp)/"data"
        subprocess.run(["curl","-fLsS","--max-time","30","--max-filesize",str(b-a+1),
                        "--range",f"{a}-{b}","-D",str(h),url,"-o",str(out)],check=True)
        assert f"content-range: bytes {a}-{b}/{TOTAL}" in h.read_text().lower()
        data=out.read_bytes()
        assert len(data)==b-a+1
        return data
def files():
    paths={k:Path(EVENT+"-IMRESIGMAHMv1-"+k+".hdf5") for k in ("eccentric","circular")}
    if not all(p.exists() for p in paths.values()):
        tail=1698010000
        tmp=Path("release-index.sparse")
        try:
            with tmp.open("wb") as f:f.seek(tail);f.write(ranged(tail,TOTAL-1))
            with ZipFile(tmp) as z:
                allfiles=z.infolist()
                targets=[i for i,x in enumerate(allfiles) if any(x.filename.endswith("/"+p.name) for p in paths.values())]
                assert len(targets)==2 and targets[1]==targets[0]+1
                ranges=[(allfiles[i].header_offset,allfiles[i+1].header_offset-1) for i in targets]
            with tmp.open("r+b") as f:
                for a,b in ranges:
                    assert 0<b-a<8000000
                    f.seek(a)
                    f.write(ranged(a,b))
            with ZipFile(tmp) as z:
                for p in paths.values():
                    x=next(f for f in z.infolist() if f.filename.endswith("/"+p.name))
                    p.write_bytes(z.read(x))
        finally:
            tmp.unlink(missing_ok=True)
    for k,p in paths.items():check(p,k)
    return paths

def curve_tail(path,stroke,th):
    # Tick positions read directly along the native Figure 14 x-axis: 0, .05.
    x0,x1=22.208853,53.740606
    xcut=x0+(x1-x0)*th/.05
    tree=ET.parse(path)
    curve=max((el.attrib["d"] for el in tree.iter() if el.attrib.get("stroke")==stroke),key=len)
    cs=re.findall(r'([MHV])([^MHV]+)',curve)
    x,y=map(float,cs[0][1].split());base=y
    den=area=lo=hi=0.
    for command,vals in cs[1:]:
        for z in map(float,vals.split()):
            if command=="V":
                y=z
            else:
                assert command=="H" and z>x and y>=base-1e-5
                w=max(0,y-base);full=(z-x)*w
                den+=full;area+=max(0,z-max(x,xcut))*w
                lo+=full*(x>=xcut);hi+=full*(z>xcut)
                x=z
    assert den>0
    return area/den,lo/den,hi/den

def go():
    paths=files()
    svg=Path("fig14.svg")
    if not svg.exists():subprocess.run(["curl","-fLsS","--max-time","20",FIG,"-o",str(svg)],check=True)
    check(svg,"svg")
    with h5py.File(paths["eccentric"]) as e,h5py.File(paths["circular"]) as c:
        U=e["posterior/eccentricity"][:]
        assert abs(e["log_noise_evidence"][()]-c["log_noise_evidence"][()])<1e-9
        logbf=(e["log_evidence"][()]-c["log_evidence"][()])/np.log(10)
    lower,upper=.0006,.45
    w=np.where(U>=lower,(upper/np.maximum(U,lower))/np.log(upper/lower),0.)
    print("released sample count",len(U),"uniform log10 BF",format(logbf,".6f"))
    print("log-uniform reweight all e:",logbf+np.log10(w.mean()))
    for t in (.05,.10):
        base=curve_tail(svg,"#0072b2",t)[0]
        assert abs(base-np.mean(U>=t))<.003
        fig,lo,hi=curve_tail(svg,"#009e73",t)
        v=w*(U>=t)
        logpart=logbf+np.log10(v.mean())
        implied=.50+np.log10(fig)
        print("e floor",t,"baseline observed/tail figure",round(np.mean(U>=t),6),round(base,6))
        print("  same-prior replay contribution, direct-figure contribution",logpart,implied,
              "factor",10**(logpart-implied),"ratio bounds",10**(logpart-.50)/hi,10**(logpart-.50)/lo)
        print("  reweighted posterior mass",v.sum()/w.sum(),"direct",fig,"bin boundaries",lo,hi)
        print("  band reweight effective equal-weight count",v.sum()**2/(v@v))
if __name__=="__main__":go()
