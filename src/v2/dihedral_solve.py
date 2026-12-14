"""Exhaustive search modulo changes of fibre orientation and origin.

For a tested form, the admissible residual table at depth j is exactly
the table of values extendible in that one form by the unused columns.
Back-projecting the tables costs at most d log2(L) array rotations per
card. Tests for different forms remain necessary conditions only.
"""
import dihedral as di
from dihedral import np,math,itertools,lru_cache,OUT
import sys,time,json
from collections import Counter
from pathlib import Path
DATA=OUT/'search/dihedral'
NAMES=['a3_0','a6_3','g7_0','a7_10','g10_1','a6_5','a9_28']

@lru_cache(512)
def project(key,L,g,space):
    if not space:return di.bound(key,L)>=g
    v=space[-1];a=project(key,L,g,space[:-1])
    if a.all():return a
    t=1
    while t<L:
        a=a|np.roll(a,tuple(int(x)*t for x in v),axis=tuple(range(len(v))))
        t*=2
    return a

def constraint(key,R,L,g,remaining):
    space=set()
    for j in remaining:
        a=tuple(R[:,j].tolist())
        if any(a):space.add(min(a,tuple(-x for x in a)))
    return project(key,L,g,tuple(sorted(space)))

def solve(name,v,L,g,verbose=0):
    forms=di.linear(name,v)
    f=math.gcd(2,L);pivot=v.index(1)
    order=[pivot];todo=list(range(len(v)));todo.remove(pivot)
    h=np.arange(f,dtype=np.int16).reshape(-1,1)
    visits=[]
    while True:
        checks=[]
        for key,R in forms:
            t=constraint(key,R,L,g,todo)
            if t.all():continue
            checks.append((float(t.mean()),t,R[:,order],R[:,-1]))
        visits.append(len(h))
        for _,t,m,c in sorted(checks,key=lambda q:q[0]):
            assert max(np.abs(m).sum(1))*L+max(np.abs(c))<32767
            r=m.astype(np.int16)@h.T+c[:,None].astype(np.int16)
            h=h[t[tuple(r%L)]]
            if not len(h):break
        if verbose:print(L,g,len(order),order,visits[-1],len(h),len(checks),flush=True)
        if not len(h) or not todo:break
        # Minimize a heuristic next-layer volume. Every unused column is still
        # assigned in full, so this affects time, never the set of solutions.
        def cost(i):
            rest=[j for j in todo if j!=i]
            weight=1
            for key,R in forms:
                if R[:,i].any():weight*=float(constraint(key,R,L,g,rest).mean())
            return weight,i
        j=min(todo,key=cost);todo.remove(j);order.append(j)
        assert len(h)*L<25_000_000
        h=np.column_stack((np.repeat(h,L,axis=0),np.tile(np.arange(L,dtype=np.int16),len(h))))
    if len(h):
        h=h[:,np.argsort(order)]
        # A global reflection negates all shifts. Renormalize the pivot to
        # itself with a translation of v*pivot.
        h=h[[tuple(w)<=tuple((-w+2*w[pivot]*np.array(v))%L)for w in h]]
    return h.tolist(),visits

def inventory(names=NAMES):
    for name in names:
        for v,num in di.signreps(name):
            forms=di.linear(name,v)
            for L,g in di.strict(name):
                if name=='a6_3':
                    if any(len(k[0])==1 and not any(k[-1]) for k,R in forms):continue
                if any(int(di.bound(k,L).max())<g for k,R in forms):continue
                yield name,v,L,g
        di.metric.cache_clear();di.unitmetric.cache_clear();di.bound.cache_clear();project.cache_clear()

def collect(names=NAMES):
    for name,v,L,g in inventory(names):
        h,visits=solve(name,v,L,g)
        print(name,''.join(map(str,v)),L,g,len(h),visits,flush=True)
        yield [name,list(v),L,g,h]
if __name__=='__main__':
    t=time.monotonic()
    for _ in collect(sys.argv[1:]or NAMES):pass
    print('seconds',time.monotonic()-t)
