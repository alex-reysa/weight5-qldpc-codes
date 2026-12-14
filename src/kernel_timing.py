"""Screening checks on the reported three-term actions, including both Gram orientations."""
from timeit import repeat
import json
from pathlib import Path
import numpy as np
from fast import rank,gram,kernel
from exact import dense
from tile_search import fast
import ctypes as ct
def measure(call,n=5000):
    return min(repeat(call,number=n,repeat=3))*1e6/n
def verify():
    for path in sorted(Path('results').glob('clp_*.json')):
        doc=json.loads(path.read_text());n=doc['n'];m=n//4
        H=dense(doc['hx'],n)
        a=H[:m,:m]
        cols=np.ascontiguousarray(a.T.nonzero()[1].reshape(m,3),np.int32)
        rows=np.ascontiguousarray(a.nonzero()[1].reshape(m,3),np.int32)
        for matrix,indices in ((a.T@a,rows),(a@a.T,cols)):
            np.fill_diagonal(matrix,0)
            assert matrix.max()<3 and np.count_nonzero(matrix==2)==2*gram(indices)
        print(doc['name'],'cycles',gram(rows),'column Gram us',measure(lambda:gram(rows)),
              'rank us',measure(lambda:rank(H),200),'kernel us',measure(lambda:kernel(H),200),flush=True)
    tri=np.array([[0,0],[3,0],[0,3],[3,3],[3,0],[0,3]],np.int32)
    p=ct.c_void_p(tri.ctypes.data)
    assert fast.lib.mixed3(p)==18
    print('mixed area kernel us',measure(lambda:fast.lib.mixed3(p),50000))
if __name__=='__main__':verify()
