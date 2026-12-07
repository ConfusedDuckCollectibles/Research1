"""Read only pinned archive bytes with passive stand-ins for xarray and pandas."""
import numpy as np,pickle
from pathlib import Path
classes={}
class Box:
    def __new__(cls,*args,**kwargs):
        self=super().__new__(cls);self.args=args;self.kwargs=kwargs;return self
    def __setstate__(self,s):self.state=s
class ArrayReader(pickle.Unpickler):
    def find_class(self,mod,name):
        safe={('numpy','ndarray'):np.ndarray,('numpy','dtype'):np.dtype,
              ('numpy._core.multiarray','_reconstruct'):np.core.multiarray._reconstruct}
        if (mod,name) in safe:return safe[mod,name]
        if (mod,name)==('pandas.core.indexes.base','_new_Index'):
            return lambda index_class,state: state
        passive={('xarray.core.dataset','Dataset'),('xarray.core.dataarray','DataArray'),
                 ('xarray.core.variable','Variable'),('xarray.core.variable','IndexVariable'),
                 ('xarray.core.indexes','PandasIndex'),('xarray.core.indexing','PandasIndexingAdapter'),
                 ('pandas.core.indexes.base','Index')}
        if (mod,name) in passive:
            return classes.setdefault((mod,name), type(name,(Box,),{}))
        raise ValueError(f'Unsupported type {mod}.{name}')
def read(path):
    with open(path,'rb') as f:return ArrayReader(f).load()
if __name__=='__main__':
    for p in list(Path('.').glob('1.0_IPM_Prior*.pkl'))+list(Path('.').glob('0.5*.pkl')):
        a=read(p)
        print(p,type(a),a.state)
