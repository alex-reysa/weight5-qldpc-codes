"""Independent six-cycle consistency check for period-four projected matchings.
Enumerate local placements with explicit arcs, then join on labels using a
bit set implementation, separately from the one-hot SAT implementation.
"""
import quartet_four as main
from itertools import combinations,permutations,product
from functools import lru_cache
from collections import Counter,defaultdict
from pysat.solvers import Solver
import numpy as np
import networkx as nx
from codes import OUT,read
import time
edges=list(combinations(range(4),2))
facets=list(combinations(range(4),3))
def classes():
    # Enumerate the tree coordinates by minimizing over three relative
    # vertex locations. This is independent of the graph metric BFS.
    shift=np.indices((20,20,20)).reshape(3,-1).T
    length=np.minimum(np.arange(20),20-np.arange(20))
    cost=np.sum(length[shift],axis=1)
    best=np.full((20,20,20),120)
    for (a,b,c),price in zip(shift,cost):
        if price>=12:continue
        x,y,z=[length[(np.arange(20)+w)%20]for w in (b-a,c-a,c-b)]
        best=np.minimum(best,price+x[:,None,None]+y[None,:,None]+z)
    seen=set();sets=[]
    for h in map(tuple,np.argwhere(best>=12).tolist()):
        if h in seen:continue
        mat=np.zeros((4,4),int)
        for (a,b),v in zip(edges[3:],h):mat[a,b]=v;mat[b,a]=-v
        orbit=set()
        for order in permutations(range(4)):
            q=tuple(int((mat[order[i],order[j]]-mat[order[0],order[j]]+mat[order[0],order[i]])%20)
                    for i,j in edges[3:])
            assert best[q]>=12
            orbit.add(q)
        assert h==min(orbit) and not orbit.intersection(seen)
        seen.update(orbit);sets.append(h)
    assert len(seen)==np.count_nonzero(best>=12)
    assert sets==main.catalogue(20,20)
    return sets

def var(a,t):return int(4*a+t%4+1)
@lru_cache(64)
def steps(r,double):
    if not double:
        # Explicit shortest arcs from 0 to r with the ties oriented both ways.
        if r==0:return 0,()
        if r==10:return 10,(0,1)
        return (r,(0,))if r<10 else (20-r,(1,))
    def interval(i):return {(i+j)%20 for j in range(10)}
    x=interval(0)^interval(r)
    return len(x),tuple(i for i,t in enumerate((0,r))if t in x)
def local(h):
    clauses=set()
    for t in range(4):
        for a in range(4):
            ids=tuple(var(2*i+r.index(a),t) for i,r in enumerate(edges)if a in r)
            clauses.add(ids)
            for x,y in combinations(ids,2):clauses.add((-x,-y))
        for j,r in enumerate((0,0,0,*h)):
            clauses.add((-var(2*j,t),-var(2*j+1,t-r)))
    grid=np.indices((20,20,20),dtype=np.int16).reshape(3,-1)
    a,b,c=grid
    vals=np.array([a,b,c,b-a+h[0],c-a+h[1],c-b+h[2]])%20
    coords=np.vstack([np.zeros_like(a),grid])
    # For one site, any inward shift saves 2 over the baseline that
    # charges +1 for every mark. For the semicircle use both ends.
    for mask in range(8):
        shifts=np.array([0,0,0]+[10*(mask>>i&1) for i in range(3)],np.int16)
        r=(vals+shifts[:,None])%20
        k=2 if mask else 1
        bill=k*(8+np.minimum(r,20-r).sum(0))
        if np.min(bill)<20:return []
        identified=set()
        for i in np.flatnonzero(bill<20+8*k):
            possible=[];cost=k*8
            for j,dist in enumerate(r[:,i]):
                w,positive=steps(int(dist),bool(mask));cost+=w
                for end in positive:
                    x=edges[j][end]
                    for q in range(k):
                        possible.append((j,x*4+(int(coords[x,i])+q*10)%4,j*2+end))
            assert cost==bill[i]
            n=(cost-20)//2+1
            if len(possible)<n:continue
            for pick in combinations(possible,n):
                if len(set(a[1]for a in pick))<n:continue
                if not mask and len(set(a[0]for a in pick))<n:continue
                chosen=tuple((z,u%4)for j,u,z in pick)
                if chosen in identified:continue
                identified.add(chosen)
                for t in range(4):clauses.add(tuple(sorted(-var(z,y+t)for z,y in chosen)))
    sol=[]
    with Solver(name='glucose42',bootstrap_with=sorted(clauses))as s:
        while s.solve():
            bits=sorted(v for v in s.get_model()if v>0)
            assert len(bits)==16
            sol.append(bits)
            s.add_clause([-v for v in bits])
    return sorted(sol)
def check_local():
    cases=classes()
    start=time.monotonic();states=[]
    for j,h in enumerate(cases):
        a=local(h)
        b=main.project(h,limit=None)
        assert a==b,(h,len(a),len(b))
        states.extend((h,x)for x in a)
        if j%35==34:print('direct quartet',j+1,len(states),round(time.monotonic()-start,2),flush=True)
    assert len(states)==1433
    return states
if __name__=='__main__':check_local()
def word(h,sel,triangle,transpose):
    # Incidences in the physical order of the bipartite cycle. The first
    # two are at the same row, the next two at another, and so on.
    x,y,z=triangle
    if transpose:
        a=[(z,y),(z,x),(x,z),(x,y),(y,x),(y,z)]
    else:
        a=[(x,y),(y,x),(y,z),(z,y),(z,x),(x,z)]
    def slot(i,j):
        u,v=sorted([i,j]);b=edges.index((u,v))
        return 2*b+int(i==v),([0,0,0,*h][b] if i==v else 0)
    arcs=[slot(*p)for p in a]
    out=[]
    for origin in range(4):
        t=origin;bits=0
        for j,(slot_id,amount)in enumerate(arcs):
            old=t
            t+=amount*(-1 if j%2 else 1)
            value=-(old if j%2 else t) if transpose else (t if j%2 else old)
            if var(slot_id,value)in sel:bits|=1<<j
        out.append(bits)
    def pack(cells):
        return sum(((v>>k)&1)<<(4*k+j) for j,v in enumerate(cells) for k in range(6))
    return (t-origin)%20,min(pack(out[j:]+out[:j])for j in range(4))
def domains(rows):
    lists=[set(),set()];fixed=set()
    for h,s in rows:
        q=main.state(h,s)
        for k in [0,1]:
            one={}
            for tri in permutations(range(4),3):
                a=word(h,set(s),tri,k)
                assert main.key(q,tri,k)==a
                one[tri]=a
            for p in permutations(range(4)):
                b=tuple(one[tuple(v for v in p if u!=v)]for u in p)
                lists[k].add(b)
                if k==0 and p==(0,1,2,3):fixed.add(b)
    a,b=lists
    print('unreduced relations',len(a),len(b),len(fixed),flush=True)
    # A link value has to occur in both tables. The tables are
    # permutation complete. Check this also for each column.
    while True:
        U={y for x in a for y in x}&{y for x in b for y in x}
        new={x for x in a if set(x)<=U},{x for x in b if set(x)<=U}
        if new==(a,b):break
        a,b=new
    return sorted(a),sorted(b),sorted(fixed&a)
def picks(t):
    while t:
        v=t&-t;t^=v;yield v.bit_length()-1
def index(data):
    ids=[defaultdict(int)for i in range(4)]
    for j,row in enumerate(data):
        for i,q in enumerate(row):ids[i][q]|=1<<j
    return ids
def direct(dom,root=True):
    A,B,fixed=dom
    ia,ib=index(A),index(B)
    def project(i,j):return j if j<i else j-1
    @lru_cache(30000)
    def invert(coord,where,k):
        r=0
        for v in picks(where):r|=ia[k][B[v][coord]]
        return r
    def recurse(i,q,seq):
        if i==5:
            assert all(m.bit_count()==1 for m in q)
            yield seq+[B[m.bit_length()-1]for m in q];return
        if i==0:rows=fixed if root else A
        else:
            bag=(1<<len(A))-1
            for j,w in enumerate(q):
                if i==j:continue
                bag&=invert(project(j,i),w,project(i,j))
                if not bag:return
            rows=[A[j]for j in picks(bag)]
        for r in rows:
            y=[v if j==i else v&ib[project(j,i)][r[project(i,j)]] for j,v in enumerate(q)]
            if all(y):yield from recurse(i+1,y,seq+[r])
    yield from recurse(0,[(1<<len(B))-1]*5,[])
def test():
    rows=check_local()
    dom=domains(rows)
    print('surviving domains',list(map(len,dom)),flush=True)
    t=time.monotonic()
    a=list(direct(dom))
    print('rooted',len(a),round(time.monotonic()-t,2),flush=True)
    b=list(direct(dom,False))
    print('unrooted',len(b),round(time.monotonic()-t,2),flush=True)
    print('glue',Counter(len(list(main.glue(r)))for r in a))
    return dom,a,b
def validate_graph():
    from css_verify import gf2_rank
    from codes import OUT,read
    p=list(combinations(range(5),2))
    A=np.array([[int(not set(i)&set(j))for j in p]for i in p],dtype=np.uint8)
    assert gf2_rank(A)==6 and np.array_equal(A,A.T)
    H=nx.Graph()
    for i in range(5):
        S=[j for j,e in enumerate(p) if i in e]
        assert len(S)==4 and not np.any(A[:,S].sum(1)%2)
        # Complementing a nonempty subset of the last three paths
        # in any labelling has nonzero image in the full cokernel.
        for a in S:
            C=[int(np.flatnonzero(A[:,u]&A[:,v])[0])for u,v in combinations((j for j in S if j!=a),2)]
            assert gf2_rank(np.column_stack([A,np.eye(10,dtype=np.uint8)[:,C]]))==9
    old=read(OUT/'codes/qc_400_8_19.json')['spec']
    H.add_edges_from((i,j+10)for i,j,k in old['edges'])
    assert nx.is_isomorphic(H,nx.algorithms.bipartite.from_biadjacency_matrix(__import__('scipy').sparse.csr_matrix(A)))
    T,free=main.cycles()
    E=main.edges()
    graph=nx.Graph([((0,u),(1,v))for j,(u,v)in enumerate(E)if j not in free])
    assert nx.is_tree(graph)and len(graph)==20
    for i,e in enumerate(E):
        assert np.count_nonzero(T[:,i])==4
    for z,(i,m)in zip(T,permutations(range(5),2)):
        assert all(i in E[j][0]and m in E[j][1]for j in np.flatnonzero(z))
        assert len(np.flatnonzero(z))==6
        assert all(sum(z[j] for j,q in enumerate(E)if q[b]==w)==0 for w in p for b in [0,1])
def phase_solve(row):
    # Use 120 physical marking variables and one four-way choice on
    # each overlap, independent of the recursive mark completion.
    U,F,J,R=main.basis()
    q=sum(row[:5],())
    v=np.zeros(30,int);v[F]=(R@np.array([q[j][0]for j in J]))%20
    assert list(U@v%20)==[m[0]for m in q]
    cnf=[]
    for j,(i,m)in enumerate(permutations(range(5),2)):
        ids=list(range(121+4*j,125+4*j))
        cnf.append(ids)
        t=0
        for k,g in enumerate(main.cycle(i,m)):
            t+=int(v[g])*int(k%2==0)-int(v[g])*int(k%2==1)
            # Time at the column of this incidence, relative to the
            # beginning of the path, increases by the start phase.
            y=t-int(v[g]) if k%2==0 else t
            for b in range(4):
                for pos,label in enumerate(ids):
                    z=1+4*g+(b+y+pos)%4
                    cnf.append([-label,z if (q[j][1]>>(4*k+b))&1 else -z])
    masks=[]
    with Solver(name='glucose42',bootstrap_with=cnf)as s:
        while s.solve():
            a=[u for u in s.get_model()if abs(u)<=120]
            assert len(a)==120
            masks.append(tuple(sum(1<<k for k in range(4)if 4*e+k+1 in a)for e in range(30)))
            s.add_clause([-t for t in a])
    return [v.tolist()]+sorted(masks)
@lru_cache(None)
def turn(v,p):
    # Reordering the labels can change the starting vertex or reverse
    # the walk. Each passage across its seam shifts the masks by h.
    h,m=v
    sign=1 if (p[1]-p[0])%3==1 else -1
    k=2*p[0]-(sign<0)
    def order(t):
        val=0
        for j in range(6):
            r,i=divmod(k+j*sign,6)
            for a in range(4):
                val|=((m>>(4*i+(a+t+r*h)%4))&1)<<(4*j+a)
        return val
    return (h*sign)%20,min(map(order,range(4)))
@lru_cache(None)
def permute_star(r,p):
    def face(i):
        vals=tuple(j for j in p if j!=i)
        return turn(r[i],tuple(j-int(j>i)for j in vals))
    return tuple(map(face,p))
def relabel(w,p):
    def one(i,k):
        order=tuple(j-int(j>i)for j in p if j!=i)
        return permute_star(w[5*k+i],order)
    return tuple(one(i,k)for k in range(2)for i in p)
def verify():
    validate_graph()
    dom,a,b=test()
    assert list(map(len,dom))==[1224,1224,65]and (len(a),len(b))==(255,5448)
    # Fixing the ordering at vertex zero is valid since the remaining
    # four labels may be permuted arbitrarily. Check it on each domain.
    assert set(dom[0])=={permute_star(r,p) for r in dom[2] for p in permutations(range(4))}
    # Every labelled solution can be put in the anchored list by one
    # common permutation of all five labels fixing label zero.
    whole={tuple(w)for w in a}
    for w in b:
        assert any(relabel(w,(0,*p))in whole for p in permutations(range(1,5))
                   if permute_star(w[0],tuple(i-1 for i in p))in set(dom[2]))
    other=list(main.connect(dom[:2],dom[2],cap=None))
    assert sorted(other)==sorted(a)
    bundles=[phase_solve(r)for r in a]
    assert Counter(map(len,bundles))=={1:4,2:242,5:9}
    assert main.candidates(bundles)==[(tuple(v),tuple(m)) for v,m,k,w in read(main.STORE)]
    main.archive()
