"""Little-endian packed GF(2) kernels. Every heuristic returns a witness."""
import ctypes as ct
from pathlib import Path
import numpy as np

lib=ct.CDLL(str(Path(__file__).with_name('libfast_qec.so')))
ptr=ct.c_void_p
lib.qrank.argtypes=[ptr,ct.c_int,ct.c_int,ptr]
lib.gram.argtypes=[ptr,ct.c_int,ct.c_int]

def pack(a):
    h,n=a.shape
    if not 0<n<=768:
        raise ValueError(n)
    b=np.zeros((h, (n+63)//64),dtype='<u8')
    b.view('u1')[:,:(n+7)//8]=np.packbits(a,axis=1,bitorder='little')
    return b

def unpack(a,n):
    return np.unpackbits(a.view('u1'),axis=1,bitorder='little')[:,:n].copy()

def rank(a):
    b=pack(a)
    return lib.qrank(b.ctypes.data,*a.shape,None)

def kernel(a):
    h,n=a.shape
    b=pack(a)
    k=np.empty((n,b.shape[1]),dtype='<u8')
    r=lib.qrank(b.ctypes.data,h,n,k.ctypes.data)
    return unpack(k[:n-r],n)

def gram(support):
    s=np.ascontiguousarray(support,dtype=np.int32)
    return lib.gram(s.ctypes.data,*s.shape)

lib.isd.argtypes=[ptr,ct.c_int,ptr]+[ct.c_int]*7+[ct.c_uint64,ptr]

def isd(check,stabs,trials=32,goal=0,deep=True,threads=1,seed=123,sym=False):
    """Search ker(check) outside span(stabs). For symplectic use check=[Z|X]."""
    n=check.shape[1]
    assert n==stabs.shape[1] and (not sym or n%2==0)
    b,s=pack(kernel(check)),pack(stabs)
    v=np.zeros((1,s.shape[1]),dtype='<u8')
    d=lib.isd(b.ctypes.data,len(b),s.ctypes.data,len(s),n,sym,trials,goal,deep,threads,seed,v.ctypes.data)
    if not 0<d<=n: raise ValueError('No logical found. Check k, dimensions and thread count.')
    return d,unpack(v,n)[0]
