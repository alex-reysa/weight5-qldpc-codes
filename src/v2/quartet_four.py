"""Join period-four matching restrictions in the two sectors along six-cycles.
The Desargues graph is incidence between pairs and triples of five labels.
A star through label a gives a primal quartet. Triples avoiding b give a
dual one. If a != b, they share a hexagon, otherwise no edges are shared.
"""
from period_four import *
from functools import lru_cache
from itertools import permutations
from collections import defaultdict
def state(h,x):
    m=tuple(sum(int(lit(a,t)in x)<<t for t in range(4))for a in range(12))
    v=sum(((0,b) for b in (0,0,0,*h)),())
    return v,m
def serial(a,b,c):
    def ordered(i,j):
        p=(min(i,j),max(i,j));k=2*P.index(p)
        return (k,k+1)if i<j else (k+1,k)
    return ordered(a,b)+ordered(b,c)+ordered(c,a)
@lru_cache(None)
def walk(order,opposite):
    e=serial(*order)
    # j -> ijk -> k -> ikl -> l -> ilj -> j on the primal side.
    # Triple ijk is labelled l on the opposite star and pair ij
    # lies between k and l there. Its local edge numbers are 3,4,5,0,1,2.
    if opposite:e=e[3:]+e[:3]
    return e
def key(q,order,opposite=False):
    V,M=q
    e=walk(tuple(order),opposite)
    masks=[];z=0
    for j,k in enumerate(e):
        # z is physical time at the tail of this step for a zero initial time.
        if j%2:z-=V[k]
        if opposite:
            masks.append(sum(1<<t for t in range(4) if M[k]>>((-t-z-V[k])%4)&1))
        else:
            masks.append(sum(1<<t for t in range(4) if M[k]>>((t+z)%4)&1))
        if not j%2:z+=V[k]
    seq=sum(v<<(4*i)for i,v in enumerate(masks))
    for j in range(3):
        masks=[(v>>1)|((v&1)<<3) for v in masks]
        seq=min(seq,sum(v<<(4*i)for i,v in enumerate(masks)))
    return z%20,seq
def solve_all(engine='cadical195'):
    rows=[];hist=Counter();freq=Counter()
    classes=catalogue(20,20)
    for h in classes:
        sols=project(h,engine,None)
        for x in sols:rows.append((h,x))
        hist[len(sols)>0]+=1
        freq.update(period(x)for x in sols)
    print('local restrictions',len(classes),hist,freq,flush=True)
    return rows
def arc(states):
    need=[];gives=[]
    for q in states:
        need.append({key(q,p)for p in combinations(range(4),3)})
        gives.append({key(q,p,True)for p in permutations(range(4),3)})
    live=set(range(len(states)));counts=[]
    while live:
        union=set().union(*(gives[j]for j in live))
        counts.append((len(live),len(union)))
        nxt={j for j in live if need[j]<=union}
        if nxt==live:break
        live=nxt
    return sorted(live),counts
if __name__=='__main__':
    rows=solve_all()
    states=[state(*r)for r in rows]
    ids,count=arc(states)
    print('support',count,Counter(period(rows[j][1])for j in ids))
    print(Counter(rows[j][0] for j in ids).most_common(9))
def images(states,side):
    out={}
    for q in states:
        ids={w:key(q,w,side)for w in permutations(range(4),3)}
        for p in permutations(range(4)):
            a=tuple(ids[p[:i]+p[i+1:]]for i in range(4))
            out.setdefault(a,(q,p))
    return out
def connect(options,anchor=None,engine='cadical195',cap=10000):
    # Match cycle predicates on K_{5,5} minus the five diagonal edges.
    # Local tetrahedron labels refer to the four other labels in increasing order.
    a=[{}for j in range(10)];y={};last=0;f=[]
    for j in range(10):
        side=j//5
        for k,row in enumerate(options[side]):
            last+=1;a[j][row]=last
        f.append(list(a[j].values()))
    for i in range(5):
        for j in range(5):
            if i==j:continue
            A=defaultdict(list);B=defaultdict(list)
            for row,h in a[i].items():A[row[j-(j>i)]].append(h)
            for row,h in a[j+5].items():B[row[i-(i>j)]].append(h)
            for s in sorted(set(A)|set(B)):
                last+=1;y[i,j,s]=last
                for u in (A[s],B[s]):
                    f.append([-last]+u)
                    for b in u:f.append([last,-b])
    from pysat.card import CardEnc,EncType
    for h in a:
        q=CardEnc.atmost(list(h.values()),bound=1,top_id=last,encoding=EncType.seqcounter)
        last=q.nv;f.extend(q.clauses)
    print('cnf',last,len(f),flush=True)
    with Solver(name=engine,bootstrap_with=f)as sat:
        cnt=0
        if anchor:sat.add_clause([a[0][b]for b in anchor])
        while sat.solve():
            sol=set(v for v in sat.get_model()if v>0)
            x=[next(r for r,t in b.items()if t in sol)for b in a]
            yield x
            sat.add_clause([-b[r]for b,r in zip(a,x)])
            cnt+=1
            if cap and cnt>=cap:return
def edges():
    return [(a,b)for a in combinations(range(5),2)for b in combinations(range(5),2)if not set(a)&set(b)]
def cycle(i,m):
    j,k,l=[u for u in range(5) if u not in (i,m)]
    e=edges()
    return tuple(e.index((tuple(sorted([i,x])),tuple(sorted([m,y]))))
        for x,y in ((j,l),(k,l),(k,j),(l,j),(l,k),(j,k)))
def cycles():
    import networkx as nx
    E=edges()
    G=nx.Graph()
    for i,(u,v)in enumerate(E):G.add_edge((0,u),(1,v),label=i)
    tree=nx.minimum_spanning_tree(G,weight='label')
    free=[i for i,(u,v)in enumerate(E)if not tree.has_edge((0,u),(1,v))]
    A=np.zeros((20,30),int)
    for q,(i,m)in enumerate(permutations(range(5),2)):A[q,list(cycle(i,m))]=[1,-1]*3
    return A,free
@lru_cache(1)
def basis():
    U,F=cycles();J=[0,1,2,4,5,6,8,9,10,12,13]
    H=U[J][:,F]
    R=np.rint(np.linalg.inv(H)).astype(int)
    assert np.array_equal(R@H,np.eye(11,dtype=int))
    return U,F,J,R
def glue(row):
    U,F,J,R=basis()
    data=[row[i][j-(j>i)]for i,j in permutations(range(5),2)]
    h=np.array([e[0]for e in data])
    v=np.zeros(30,int);v[F]=R@h[J]%20
    if not np.array_equal(U@v%20,h):return
    yield v.tolist()
    def lists(n,xy):
        i,j=xy
        seq=data[n][1]
        assert data[n]==row[5+j][i-(i>j)]
        z=0
        options=[{}for r in range(4)]
        for k,u in enumerate(cycle(i,j)):
            if k%2:z-=int(v[u])
            for r in range(4):options[r][u]=sum(((seq>>(4*k+(t-z+r)%4))&1)<<t for t in range(4))
            if not k%2:z+=int(v[u])
        assert z%20==h[n]
        return [q for i,q in enumerate(options)if q not in options[:i]]
    combos=[lists(n,xy)for n,xy in enumerate(permutations(range(5),2))]
    def dfs(current,others):
        if not others:
            assert len(current)==30
            yield tuple(current[j]for j in range(30));return
        k,group=min(enumerate(others),key=lambda p:len(p[1]))
        for q in group:
            full=current|q
            rest=[]
            for r,A in enumerate(others):
                if r==k:continue
                usable=[d for d in A if all(full.get(x,m)==m for x,m in d.items())]
                if not usable:break
                rest.append(usable)
            else:yield from dfs(full,rest)
    yield from dfs({},combos)
def first(sat='cadical195',cap=None):
    rows=solve_all(sat)
    states=[state(*r)for r in rows];ids,count=arc(states)
    curr=[states[j]for j in ids]
    options=[images(curr,side) for side in (False,True)]
    anchors={tuple(key(q,w) for w in reversed(list(combinations(range(4),3)))) for q in curr}
    print('join',count,list(map(len,options)),len(anchors))
    records=[];hist=Counter()
    for row in connect(options,anchors,sat,cap):
        t=list(glue(row));hist[len(t)-1]+=1
        if len(t)>1:records.append(t)
    print('signatures',sum(hist.values()),hist)
    return records
def materialize(t):
    from codes import construct
    v,m=t
    p=list(combinations(range(5),2))
    a=[(p.index(i),p.index(j)) for j,i in edges()]
    Q=np.zeros((10,10),np.uint8)
    for i,j in a:Q[i,j]=1
    E=[[i,j,k]for (i,j),k in zip(a,v,strict=True)]
    X,Z,_=construct(dict(family='cycle',a=10,b=10,L=20,edges=E))
    M=np.zeros((200,200),np.uint8)
    for (i,j,k),q in zip(E,m,strict=True):
        for t in range(20):
            M[20*i+(k+t)%20,20*j+t]=q>>(t%4)&1
    assert np.all(M.sum(1)==1) and np.all(M.sum(0)==1)
    assert np.all(X[:,:200]>=M)
    X[:,:200]^=X[:,200:]@M%2
    Z[:,200:]^=Z[:,:200]@M.T%2
    assert (X.sum(1)==5).all()and (Z.sum(1)==5).all()
    assert (X.sum(0)+Z.sum(0)==5).all()
    assert not (X@Z.T%2).any()
    return X,Z
def upper(t):
    from codes import solve
    x,z=materialize(t)
    for k in 'XZ':
        r=solve(x,z,k)
        if len(r['witness'])<20:return [k,sorted(r['witness'])]
    raise RuntimeError(t)
def candidates(rows):
    return sorted((tuple(r[0]),m)for r in rows for m in r[1:])
def archive(save=False):
    from cubic_upper import support
    from concurrent.futures import ThreadPoolExecutor
    jobs=candidates(first())
    assert len(set(jobs))==len(jobs)
    print('full assignments',len(jobs),flush=True)
    if save:
        with ThreadPoolExecutor(3)as pool:
            data=[[list(v),list(m),*q]for (v,m),q in zip(jobs,pool.map(upper,jobs),strict=True)]
        put(STORE,data)
    hist=Counter()
    for (V,M),(v,m,k,w)in zip(jobs,read(STORE),strict=True):
        assert V==tuple(v) and M==tuple(m) and k in 'XZ' and len(w)<20
        x,z=materialize((v,m))
        support(*((z,x)if k=='X'else(x,z)),w)
        hist[all(q in (0,15)for q in m),len(w)]+=1
    print('PASS period-four projections',hist,flush=True)
