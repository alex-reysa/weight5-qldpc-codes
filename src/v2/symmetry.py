"""Check graph symmetry needed for choosing the minimum quartet as root."""
from quartet_forms import get
from bases import kernel
import itertools,networkx as nx
import numpy as np
def automorphisms(s):
    p,q=get(s);m=np.eye(s,dtype=np.uint8);m[p,np.arange(s)]=1;m[q,np.arange(s)]=1
    words=[]
    for k,a in enumerate([m,m.T]):
        for w in kernel(a):
            if w.bit_count()==4: words.append(tuple((1-k)*s+i for i in range(s) if w>>i&1))
    G=nx.Graph();G.add_edges_from((int(i),int(j)+s) for i,j in np.argwhere(m))
    maps=list(nx.isomorphism.GraphMatcher(G,G).isomorphisms_iter())
    images={tuple(f[i] for i in words[0]) for f in maps}
    assert images==set.union(*(set(itertools.permutations(t)) for t in words))
    print(s,len(words),len(maps),len(images))
    return maps
if __name__=='__main__':
    for s in [7,10]:automorphisms(s)
