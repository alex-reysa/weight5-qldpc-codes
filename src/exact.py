import ctypes as ct
from pathlib import Path
import numpy as np
import time,sys,json
import fast
lib=ct.CDLL(str(Path(__file__).with_name('libexclude.so')))
I=ct.c_int;P=ct.c_void_p
lib.exclude.argtypes=[I]*4+[P]*3+[I,I,I,I,I,I,P,P,P]

def tests(c,s):
    # ker(s) mod row(c). RREF with Python integers, independent of C ISD.
    n=c.shape[1]
    def integers(rows):
        return [int.from_bytes(b,'little') for b in np.packbits(rows,axis=1,bitorder='little')]
    def reduce(rows):
        table={}
        for a in rows:
            while a:
                p=(a&-a).bit_length()-1
                if p not in table:
                    table[p]=a;break
                a^=table[p]
        return table
    stab=reduce(integers(s));check=reduce(integers(c));out=[]
    for j in range(n):
        if j in stab:continue
        a=1<<j
        for p in sorted(stab,reverse=True):
            if (a&stab[p]).bit_count()%2:a|=1<<p
        while a:
            p=(a&-a).bit_length()-1
            if p not in check:
                check[p]=a;out.append(a);break
            a^=check[p]
    return np.asarray([[(a>>i)&1 for i in range(n)] for a in out],np.uint8).reshape(-1,n)

def exclude(c,s,cap,roots=None,T=None,begin=0,canonical=False,partition=0,parts=1):
    n=c.shape[1]
    if T is None:T=tests(c,s)
    if roots is None:roots=np.arange(n)
    roots=np.ascontiguousarray(roots,dtype=np.int32)
    c,s,T=[np.ascontiguousarray(a,dtype=np.uint8) for a in (c,s,T)]
    assert len(T) and all(a.shape[1]==n for a in [c,s,T])
    v=np.empty(n,np.uint8);nodes=ct.c_uint64()
    result=lib.exclude(n,len(c),len(s),len(T),c.ctypes.data,s.ctypes.data,T.ctypes.data,
                       cap,len(roots),begin,canonical,partition,parts,roots.ctypes.data,v.ctypes.data,ct.byref(nodes))
    if result<0:raise ValueError(result)
    if result:
        assert v.sum()==result and not np.any(c@v%2) and np.any(T@v%2)
    return v.nonzero()[0].tolist(),nodes.value

def dense(rows,n):
    a=np.zeros((len(rows),n),np.uint8)
    for i,row in enumerate(rows):a[i,row]=1
    return a

def orbit_reps(n,perms,x,z):
    # Verify every claimed symmetry by direct check-row equality.
    orbits=set(range(n)); reps=[]
    for p in perms:
        assert sorted(p)==list(range(n))
        for H in (x,z):
            assert sorted(map(bytes,H[:,p]))==sorted(map(bytes,H))
    while orbits:
        q=min(orbits);orbit={q};queue=[q];reps.append(q)
        for j in queue:
            for p in perms:
                if p[j] not in orbit:orbit.add(p[j]);queue.append(p[j])
        orbits-=orbit
    return reps

def translations():
    return [[90*l+6*((i+di)%15)+(j+dj)%6 for l in range(4) for i in range(15) for j in range(6)]
            for di,dj in [(1,0),(0,3)]]

if __name__=='__main__':
    for f in sys.argv[1:]:
        doc=json.load(open(f));n=doc['n'];x,z=[dense(doc['h'+a],n) for a in 'xz']
        reps=orbit_reps(n,translations() if f.endswith('groups5_0.json') else [],x,z)
        for sector,c,s in [('X',z,x),('Z',x,z)]:
            start=time.monotonic()
            d=len(doc['witnesses'][sector][0])
            v,nodes=exclude(c,s,d-1,reps)
            print(f,sector,d,len(reps),v,nodes,time.monotonic()-start,flush=True)

def parallel(c,s,cap,roots=None,workers=8):
    from concurrent.futures import ThreadPoolExecutor
    if roots is None:roots=list(range(c.shape[1]))
    T=tests(c,s)
    # Rank qubits so coverage advances into the bulk from many directions.
    # A deterministic shuffle also avoids large first-root load imbalance.
    roots=np.random.default_rng(98137).permutation(roots)
    def chunk(job):
        i,part,parts=job
        return exclude(c,s,cap,roots[:i+2],T,i,len(roots)==c.shape[1],part,parts)
    jobs=[]
    for i in range(0,len(roots),2):
        parts=24 if i<12 and cap>=12 else 6 if i<48 and cap>=12 else 1
        jobs.extend((i,j,parts) for j in range(parts))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results=list(pool.map(chunk,jobs))
    return next((v for v,_ in results if v),[]),sum(n for _,n in results)
