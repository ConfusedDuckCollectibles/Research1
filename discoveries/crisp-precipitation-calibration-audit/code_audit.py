"""Inspect the pinned CRISP source, replay only the two split calls and tail calculation."""
import argparse
import ast
import hashlib
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from sklearn.model_selection import train_test_split

URL = "https://zenodo.org/records/19567996/files/CRISP_UP.py"
MD5 = "a20de6ba83c21c045bf4f7913a69d83d"

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("source",nargs="?")
    p=arg.parse_args()
    if p.source: src=Path(p.source).read_bytes()
    else:
        with urlopen(URL,timeout=20) as f: src=f.read()
    assert hashlib.md5(src).hexdigest()==MD5
    t=ast.parse(src)
    constants={n.targets[0].id:ast.literal_eval(n.value)
               for n in t.body if isinstance(n,ast.Assign)
               and isinstance(n.targets[0],ast.Name)
               and n.targets[0].id in ("RAIN_THRESHOLD","UNCERTAINTY_PROB_LIMIT")}
    assert constants=={"RAIN_THRESHOLD":.4,"UNCERTAINTY_PROB_LIMIT":.05}
    export=next(n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=="process_daily_product")
    for name in ("final_low","final_high"):
        a=[n for n in ast.walk(export) if isinstance(n,ast.Assign)
             and ast.unparse(n.targets[0])==name+"[wet_idx]"]
        assert len(a)==1 and ast.unparse(a[0].value).startswith("np.where(rain_mask_sub,") and ast.unparse(a[0].value).endswith(", 0.0)")
    print("Export sets both interval endpoints to zero below the 0.40 rain gate.")
    train=next(n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=="train_crisp_models")
    calls={}
    offsets={}
    for n in train.body:
        if not isinstance(n,ast.Assign) or not isinstance(n.value,ast.Call): continue
        call=n.value
        if isinstance(call.func,ast.Name) and call.func.id=="train_test_split":
            names=tuple(x.id for x in call.args)
            assert names==("X_wet_all","y_wet_all")
            kwargs={k.arg:ast.literal_eval(k.value) for k in call.keywords}
            calls[tuple(x.id for x in n.targets[0].elts)]=kwargs
        if isinstance(n.targets[0],ast.Name) and n.targets[0].id in ("q_hat_low","q_hat_high"):
            assert ast.unparse(call.func)=="np.percentile"
            offsets[n.targets[0].id]=ast.literal_eval(call.args[1])
    opt=calls[("X_opt_train","X_opt_val","y_opt_train","y_opt_val")]
    cal=calls[("X_train_reg","X_calib","y_train_reg","y_calib")]
    assert opt==dict(test_size=.2,train_size=.5,random_state=42)
    assert cal==dict(test_size=.1,random_state=42)
    lgb=next(n for n in train.body if isinstance(n,ast.FunctionDef) and n.name=="objective_lgbm")
    assert set(["X_opt_val","y_opt_val"])<={n.id for n in ast.walk(lgb) if isinstance(n,ast.Name)}
    qt=ast.unparse(train)
    assert "**best_params_lgbm" in qt and "study_lgbm.best_params" in qt
    assert set(offsets.values())=={90}
    for n in (21,137,10000,100003):
        x=np.arange(n)
        _a,v,_b,yv=train_test_split(x,x,**opt)
        _a,c,_b,yc=train_test_split(x,x,**cal)
        pi=np.random.RandomState(42).permutation(n)
        assert np.array_equal(v,pi[:len(v)]) and np.array_equal(c,pi[:len(c)])
        assert np.array_equal(c,v[:len(c)]) and np.array_equal(c,yc)
        print(f"wet rows {n}: validation {len(v)}, calibration {len(c)}, overlap {len(np.intersect1d(v,c))}")
    # Uniform positive outcome in [0,100] with oracle raw 5th/95th quantiles.
    # Use a dense deterministic calibration grid. For p=1, best=50, the
    # release's nonnegative floor and 1.2x cap do not enlarge this interval.
    y=np.linspace(0.,100.,100001)
    ql=np.percentile(5-y,offsets["q_hat_low"])
    qh=np.percentile(y-95,offsets["q_hat_high"])
    lo=max(0.,min(50.,5-ql));hi=max(60.,95+qh)
    assert abs(lo-10.)<1e-10 and abs(hi-90.)<1e-10
    print(f"Uniform example: archive rule gives [{lo:.2f},{hi:.2f}], coverage {(hi-lo)/100:.2%}.")
    lo95=5-np.percentile(5-y,95)
    hi95=95+np.percentile(y-95,95)
    print(f"For comparison, 95th-percentile offsets per side give [{lo95:.2f},{hi95:.2f}].")

if __name__=="__main__": main()
