"""Read genbg graph6 classes. Derive projected kernel words and cycle-space gauge."""
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import json
from math import gcd,lcm
import numpy as np
ROOT=Path('results/xiper_downloads/bases2/out')
def bases(name):
    n=int(name[1:])
    for data in (ROOT/(name+'.g6')).read_bytes().splitlines():
        m=data[0]-63;adj=np.zeros((m,m),np.uint8)
        bits=np.unpackbits((np.frombuffer(data[1:],dtype=np.uint8)-63)[:,None],axis=1)[:,2:].ravel()
        adj[np.tril_indices(m,-1)]=bits[:m*(m-1)//2]
        adj|=adj.T
        assert np.all(adj.sum(0)==3)
        if name[0]=='c':
            edges=np.argwhere(np.triu(adj)>0);mat=np.zeros((m,len(edges)),np.uint8)
            for j,(a,b) in enumerate(edges):mat[a,j]=mat[b,j]=1
            yield mat
        else:
            assert n*2==m and not np.any(adj[:n,:n])
            yield adj[:n,n:]
def kernel(a):
    r,c=a.shape;d={}
    for row in a:
        v=int.from_bytes(np.packbits(row,bitorder='little'),'little')
        while v:
            p=(v&-v).bit_length()-1
            if p in d:v^=d[p]
            else:d[p]=v;break
    out=[0]
    for j in range(c):
        if j in d:continue
        x=1<<j
        for p in sorted(d,reverse=True):
            if (d[p]&x).bit_count()%2:x|=1<<p
        out.extend([x^y for y in out])
    return sorted(out[1:],key=int.bit_count)
def info(a):
    u,v=kernel(a),kernel(a.T)
    return (len(u)+1).bit_length()+(len(v)+1).bit_length()-2,tuple(min((w.bit_count() for w in p),default=999) for p in (u,v))
def supports(m):
    return [[int(i),int(j)] for i,j in np.argwhere(m)]
def edge_ids(a):
    e=supports(a);m,n=a.shape
    ids=list(range(m+n));v=[]
    for i,(r,c) in enumerate(e):
        u,w=ids[r],ids[m+c]
        if u==w:v.append(i)
        else:ids=[u if j==w else j for j in ids]
    assert len(set(ids))==1
    return e,v
def iso():
    from collections import defaultdict
    keep={}
    for glob in [f'g{j}' for j in range(7,15)]+[f'a{j}' for j in range(3,12)]+[f'c{j}' for j in range(4,15,2)]:
        counts=Counter()
        for j,m in enumerate(bases(glob)):
            k,(d,e)=info(m);counts[k,min(d,e)]+=1
            if k>=4:keep[glob+'_'+str(j)]=dict(shape=m.shape,minimum=[d,e],k=k,edges=supports(m))
        print(glob,sum(counts.values()),sorted(counts.items(),reverse=True)[:7])
    Path('results/v2/search/projections.json').write_text(json.dumps(keep))
if __name__=='__main__':iso()
