"""Low overhead CSC wrapper. The library validates each individual syndrome."""
import ctypes as ct,os
import numpy as np
from scipy.sparse import csc_matrix
from circuits import events
def matrices(dem):
    rows=[];ptr=[0];obs=[];probs=[]
    assert dem.num_observables<=64
    for ds,ls,p in events(dem):
        assert 0<p<.5 and len(set(ds))==len(ds)
        rows.extend(ds);ptr.append(len(rows));obs.append(sum(1<<i for i in ls));probs.append(p)
    rows,ptr=map(lambda x:np.array(x,np.int32),(rows,ptr))
    H=csc_matrix((np.ones(len(rows),np.uint8),rows,ptr),shape=(dem.num_detectors,len(probs)))
    H.sort_indices()
    return H,np.array(obs,np.uint64),np.array(probs,np.float64)
def pack(a):
    return np.ascontiguousarray(np.packbits(np.pad(a,((0,0),(0,64-a.shape[1]))),axis=1,bitorder='little')).view('<u8').ravel()
def decode(mats,det,alpha=.8,it=30):
    H,O,p=mats;m,n=H.shape
    lib=ct.CDLL(os.environ.get('BPLIB','/tmp/bp.so'))
    lib.decode.argtypes=[ct.c_int]*4+[ct.c_double]+[ct.c_void_p]*8
    a=np.ascontiguousarray(det,dtype=np.uint8)
    assert a.shape[1]==m and len(a)%lib.lanes()==0 and H.indices.dtype==H.indptr.dtype==np.int32
    corr=np.empty((len(a),n),np.uint8);iters=np.empty(len(a),np.uint8)
    pref=np.empty(len(a),np.int32);dur=np.empty(2,np.float64)
    res=lib.decode(m,n,len(a),it,alpha,*(r.ctypes.data for r in [H.indices,H.indptr,p,a,corr,iters,pref,dur]))
    assert res==0
    pred=np.array([np.bitwise_xor.reduce(O[w.nonzero()[0]]) for w in corr],np.uint64)
    return pred,iters,pref,dur,corr
