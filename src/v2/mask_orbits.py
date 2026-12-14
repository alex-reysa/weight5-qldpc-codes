"""Symmetries of the displayed circulant arrays, compatible with syndrome extraction."""
from hybrid import *
import networkx as nx
from functools import lru_cache
N='mask_252_6_16'

@lru_cache(8)
def orbits(name):
    d,C,S,L,m,sets,Ms=case(name,'X')
    sp=d['spec'];g=nx.Graph();n=d['n'];r=m//L
    for k,e in enumerate([sp['ex'],sp['ez']]):
        for i,j,t in e:g.add_edge(i+k*r,j+2*r,shift=t)
    graphs=[]
    for k in (0,1):
        h=g.copy()
        for i in h:h.nodes[i]['type']=i//r^k
        graphs.append(h)
    T=list(nx.bfs_edges(g,0));res=[]
    for flip,H in enumerate(graphs):
        iso=nx.isomorphism.GraphMatcher(graphs[0],H,node_match=lambda a,b:a['type']==b['type'])
        for phi in iso.isomorphisms_iter():
            for s in [1,-1]:
                t={0:0}
                for i,j in T:t[j]=(t[i]+(1 if j<2*r else -1)*(g[phi[i]][phi[j]]['shift']-s*g[i][j]['shift']))%L
                if any((s*g[i][j]['shift']+t[i]-t[j]-g[phi[i]][phi[j]]['shift'])%L for j in range(2*r,4*r)for i in g[j]):continue
                u=np.array([(phi[i]-r*2)*L+(s*h+t[i])%L for i in range(2*r,4*r)for h in range(L)])
                assert sorted(u.tolist())==list(range(n))
                for k,A in enumerate((S,C)):
                    rows=np.array([(phi[i]%r)*L+(s*h+t[i])%L for i in range(k*r,(k+1)*r)for h in range(L)])
                    assert np.array_equal(A,(S,C)[k^flip][rows][:,u])
                res.append((flip,u))
    return res
if __name__=='__main__':print('symmetries',Counter(f for f,u in orbits(N)))
