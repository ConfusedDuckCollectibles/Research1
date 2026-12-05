"""Independent FITS-header check via CFITSIO; requires the system CFITSIO library."""
from ctypes import CDLL, byref, c_int, c_long, c_double, c_void_p, create_string_buffer
from ctypes.util import find_library
from pathlib import Path
import sys
lib=CDLL(find_library('cfitsio') or 'libcfitsio.so')
path=Path(sys.argv[1] if len(sys.argv)>1 else 'zenodo-inputs/G395H_subCube.fits')
f=c_void_p(); status=c_int()
def call(name,*args):
    result=getattr(lib,name)(*args,byref(status))
    if result or status.value: raise RuntimeError(name,status.value)
call('ffopen',byref(f),str(path).encode(),c_int(0))
try:
    dims={}
    for i in (2,3,4,5):
        typ=c_int()
        call('ffmahd',f,c_int(i),byref(typ))
        name=create_string_buffer(81)
        call('ffgkys',f,b'EXTNAME',name,None)
        n=c_int()
        call('ffgidm',f,byref(n))
        arr=(c_long*n.value)()
        call('ffgisz',f,c_int(n.value),arr)
        dims[name.value.decode()]=tuple(arr)
        if name.value==b'SCI':
            vals=[]
            for k in (b'CRVAL3',b'CRPIX3',b'CDELT3',b'PC3_3'):
                v=c_double()
                call('ffgkyd',f,k,byref(v),None)
                vals.append(v.value)
            crv,crp,delta,pc=vals
            low,high=(crv+(j-crp)*delta*pc for j in [1,arr[2]])
    print(dims)
    print(f'{low:.12f} {high:.12f}')
    assert dims=={'SCI':(59,49,2182),'ERR':(59,49,3610),'DQ':(59,49,3610),'WMAP':(59,49,3610)}
    assert abs(high-5.000327384186674)<1e-10
finally:
    call('ffclos',f)
