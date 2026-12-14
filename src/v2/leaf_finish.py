"""Last few incomplete double matchings and zero rows of the parity support."""
from leaf_assign import *
from winding_extra import match
from bases import edge_ids
import networkx as nx
def connected_zero():
    # A double touching an isolated vertex of M must end at a leaf
    # in the only component of positive rank, if there is one.
    yield np.array([[2]],np.uint8)
    for h in (1,2,3):
        a=np.ones((1,h),np.uint8)
        for y in range(h+1):
            for x in range((h==1)+1):
                if not x+y:continue
                z=np.zeros((1+y,h+x),np.uint8)
                z[:1,:h]=a
                if x:z[0,h]=2
                for j in range(y):z[j+1,j]=2
                yield z

def graph(m):
    h=nx.Graph()
    for i,j in np.argwhere(m):h.add_edge(i,len(m)+j,weight=int(m[i,j]))
    return h
def classify(tail):
    ans=[];gs=[];em=nx.isomorphism.categorical_edge_match('weight',0)
    for m,L,g in tail:
        G=graph(m)
        i=next((k for k,a in enumerate(gs)if nx.is_isomorphic(a,G,edge_match=em)),None)
        if i is None:ans.append((m,set()));i=len(gs);gs.append(G)
        ans[i][-1].add((L,g))
    return [(m,sorted(z))for m,z in ans]

def coords(m):
    E,V=edge_ids(m);o=np.zeros(m.shape+(int(m.sum())-sum(m.shape)+1,),int)
    for j,p in enumerate(V):o[*E[p],j]=1
    z=o.copy()
    for j,(a,b) in enumerate(np.argwhere(m==2)):z[a,b,len(V)+j]=1
    assert z.shape[2]==len(V)+np.count_nonzero(m==2)
    return o,z
def pair_forms(m,extra=0):
    o,z=coords(m)
    for b,x,y in ((m,o,z),(m.T,o.transpose(1,0,2),z.transpose(1,0,2))):
        W=np.array([[w>>j&1 for j in range(len(b))]for w in kernel(b.T%2)],int).reshape(-1,len(b))
        for v in kernel(b%2):
            K=[j for j in range(b.shape[1])if v>>j&1]
            for more in itertools.combinations_with_replacement(range(b.shape[1]),extra):
                q=K+list(more)*2;w=len(q)
                B=b[:,q]
                if int(B.sum())//2-w+1>3:continue
                def opts(i,row):
                    e=[(j,t)for j in range(len(q))for t in range(row[j])]
                    for h in match(list(range(len(e)))):
                        if any(q[e[p][0]]==q[e[r][0]]and e[p][1]==e[r][1]for p,r in h):continue
                        yield [(e[p][0],e[r][0],i,e[p][1],e[r][1])for p,r in h]
                for pair in itertools.product(*(opts(i,row)for i,row in enumerate(B))):
                    h=sum(pair,[]);t=[];known={0}
                    while len(known)<w:
                        for e in h:
                            p,r,i,a,c=e
                            if (p in known)==(r in known):continue
                            h.remove(e)
                            if r in known:p,r,a,c=r,p,c,a
                            t.append((p,r,i,a,c));known.add(r);break
                        else:break
                    if len(known)!=w:continue
                    if not h:
                        yield (w,(),()),None;continue
                    G=np.array(winding.signed(tuple(e[:2]for e in t),tuple(e[:2]for e in h),(0,)*len(h)))
                    rows=[e[2]for e in h]
                    masks=tuple(v for v in itertools.product(range(2),repeat=len(rows)) if (W[:,rows]@v%2).any())
                    H=G@np.array([(x,y)[c][i,q[r]]-(x,y)[a][i,q[p]]for p,r,i,a,c in t+h])
                    S=tuple(sorted({min(tuple(l.tolist()),tuple(-l))for l in G.T if any(l)}))
                    yield (w,S,masks),H

def local(m,ls):
    for a in range(3):
        for k,H in pair_forms(m,a):
            ls=[(L,g)for L,g in ls if cap(k,L)>=g]
            if not ls:return []
    return ls

def trial():
    for m in connected_zero():
        g=gates(gf2_rank(m%2),sum(m.shape),True);l=local(m,g)
        print('zero',m.tolist(),len(g),len(l),l[:2],flush=True)
    u=classify((np.array(m,np.uint8),L,g) for m,L,g in read(D/'trial3.json'))
    for m,g in u:
        l=local(m,g)
        print(m.shape,len(g),len(l),l[:1],flush=True)
if __name__=='__main__':trial()
