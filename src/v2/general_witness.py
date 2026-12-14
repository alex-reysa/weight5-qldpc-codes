"""Learn additional hook constraints by short deformations of data words."""
from hook_general import *
from hybrid_orbit import permute
from collections import deque
from math import comb as choose
def words(name,key,cap=6):
    doc,C,S,L,m,sets,Ms=case(name,key);d=doc['d']
    terms=layout(name,key)[2];stack=deque()
    seen=set()
    def enqueue(q):
        a=tuple(sorted(q))
        if len(a)>d+cap or a in seen:return
        seen.add(a);stack.append(a)
    for w in completion(name,key):enqueue(w)
    for w in quartet_words(name,key,cap):enqueue(w)
    for i in range(9):
        q=(i+(key=='Z')*9)*L
        a=list(range(q,q+L))
        try:support(C,S,a)
        except AssertionError:continue
        enqueue(a)
    for f in sorted((DIR/name/'general').glob('*.json')):
        item=read(f);w=set(item['support'])
        for p in item['hooks']:w.symmetric_difference_update(p)
        for flip,sites in permute(name):
            if flip==(key!=item['key']):
                u=sorted(int(sites[j])for j in w)
                support(C,S,u);enqueue(u)
    adj=defaultdict(set)
    for e in terms:adj[e[0]].add(e[1])
    H=[set(map(int,np.flatnonzero(x)))for x in S]
    while stack:
        w=stack.popleft();n=len(w);sw=set(w)
        yield w,[(j,u) for j in w for u in sorted(adj[j]&sw)]
        if n>=d+min(4,cap):continue
        overlaps=S[:,list(w)].sum(1)
        goal=min(4,cap)
        for i in np.flatnonzero(n+5-2*overlaps.astype(int)<=d+goal):
            enqueue(sw^H[i])
def match(edges,k):
    def go(E,q):
        if not q:return []
        if len(E)<q:return
        if len({v for p in E for v in p})<2*q:return
        e=E[0];a,b=e
        u=go([p for p in E[1:]if a not in p and b not in p],q-1)
        if u is not None:return [e]+u
        return go(E[1:],q)
    u=go(edges,k)
    return u
def restrict(name,key,rows,cap=6,maxw=50000,verbose=False):
    doc,C,S,L,m,sets,Ms=case(name,key);d=doc['d']
    pairs,modes,terms,ins,slots=layout(name,key)
    live=explore(name,key,rows,2)
    if not len(live):return rows
    def usable():
        return {(i,j):np.isin(live[:,i],[q for q,pattern in enumerate(modes)if j in pattern])for i in range(9)for j in range(10)}
    arrays=usable()
    gain=0
    for step,(w,edges)in enumerate(words(name,key,cap)):
        if step>=maxw:break
        k=len(w)-d+1
        if not 0<k<=len(edges):continue
        flags=np.array([arrays[terms[e]]for e in edges])
        removed=np.zeros(len(live),bool)
        for v in np.flatnonzero(flags.sum(0)>=k):
            if removed[v]:continue
            h=match([edges[i]for i in np.flatnonzero(flags[:,v])],k)
            if h is None:continue
            a=sorted(set(w)-{u for e in h for u in e})
            coeff=Counter(terms[t]for t in h)
            ids=tuple(sorted((i,j,u)for (i,j),u in coeff.items()))
            rows.append((ids,k-1,a,h));gain+=1
            removed|=np.all([arrays[terms[e]]for e in h],0)
        if removed.any():
            live=live[~removed];arrays=usable()
            if verbose:print(step,gain,len(live),flush=True)
        if not len(live):break
    print('deformed',name,key,step+1,gain,len(live),flush=True)
    return rows
if __name__=='__main__':
    for k in 'XZ':
        rr=record(PEAK,k)
        rr=restrict(PEAK,k,rr,verbose=True)
        print(explore(PEAK,k,rr,2)[:4])
