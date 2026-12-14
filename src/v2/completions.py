"""Linear coordinates of connected six-site logical completions.
A site multiset is allowed to contain duplicates. XOR can only lower its cost.
"""
from quartet_forms import get,forms
from bases import kernel
from functools import lru_cache
import itertools as it,collections
import numpy as np
@lru_cache(None)
def perms(w):return np.array(list(it.permutations(range(w))))
@lru_cache(None)
def reorder(graph,w):
    p=perms(w)
    a=p[:,[i for i,j in graph]];b=p[:,[j for i,j in graph]]
    g=np.sort(np.minimum(a,b)*w+np.maximum(a,b),axis=1)
    k=np.lexsort(g[:,::-1].T)[0]
    return p[k]
@lru_cache(None)
def gauge(graph,w):
    # Gauge out all site offsets. Chord differences give the independent cycles.
    V=np.zeros((w,len(graph)),int);known={0};tree=[]
    for _ in range(w-1):
        for i,(a,b) in enumerate(graph):
            if (a in known)==(b in known):continue
            sign=1
            if b in known:a,b=b,a;sign=-1
            tree.append(i);known.add(b);V[b]=V[a];V[b,i]-=sign;break
        else:return
    out=[]
    for i,(a,b) in enumerate(graph):
        if i in tree:continue
        t=V[b]-V[a];t[i]+=1;out.append(t)
    return np.array(out)
def channels(s):
    p,q=get(s);free,_=forms(s);m=np.zeros((s,s),int)
    for i in range(s):
        m[i,i]=1;m[p[i],i]=2+i;m[q[i],i]=s+2+i
    E=np.vstack([np.zeros((2,s+1),int),np.eye(s*2,dtype=int)[:,free]])
    for a in [m,m.T]:
        for v in kernel((a!=0).astype(np.uint8)):
            if v.bit_count() not in (4,6):continue
            base=[i for i in range(s) if v>>i&1]
            for t in ([-1] if len(base)==6 else range(s)):
                u=base if t==-1 else base+[t,t]
                d=a[:,u]
                def options(y):
                    ix=np.flatnonzero(y).tolist()
                    assert len(ix) in (0,2,4)
                    if not ix:return [[]]
                    if len(ix)==2:return [[ix]]
                    return [[(ix[0],j),tuple(i for i in ix[1:] if i!=j)] for j in ix[1:]]
                for choice in it.product(*(options(row) for row in d)):
                    pairs=[(i,j,d[k,j],d[k,i]) for k,L in enumerate(choice) for i,j in L]
                    assert len(pairs)==9
                    perm=reorder(tuple((i,j) for i,j,p,n in pairs),6)
                    pairs=sorted((perm[i],perm[j],p,n) if perm[i]<perm[j] else (perm[j],perm[i],n,p) for i,j,p,n in pairs)
                    red=gauge(tuple((i,j) for i,j,p,n in pairs),6)
                    if red is None:continue
                    mat=red@np.array([E[p]-E[n] for i,j,p,n in pairs])
                    yield (t==-1),red,mat
def catalog(s):
    tables=[];ids=[];groups=[];seen=set();n=0
    for simple,g,u in sorted(channels(s),key=lambda v:not v[0]):
        k=(g.tobytes(),u.tobytes())
        if k in seen:continue
        seen.add(k)
        if g.tolist() not in tables:tables.append(g.tolist())
        ids.append(tables.index(g.tolist()));groups.append(u.tolist());n+=int(simple)
    print(s,len(tables),len(ids),n,collections.Counter(ids))
    return [len(tables),len(ids),n]+list(np.ravel(tables))+[x for i,h in zip(ids,groups) for x in [i,*np.ravel(h)]]
if __name__=='__main__':
    import base64,zlib
    for s in [10,7]:
        v=catalog(s);print(len(v),len(base64.b64encode(zlib.compress(np.array(v,dtype=np.int16).tobytes(),9))))
