"""Independent, pure Python enumeration of high-score connected cubic projections.
No reliance on an external graph catalog for exhaustiveness."""
from double import *
from subgraph import target
from codes import put,read
import networkx as nx
from itertools import combinations_with_replacement
def bounds(s,u,twin):
    for L in range(max(12,(100+2*s-1)//(2*s)),420//(2*s)+1):
        d=target(s,L,2*u,600 if 2*s*L<=300 else 722)
        d=max(12,d)
        cap=min(L,2+(2*L)//3) if twin else L
        if d<=cap:yield L,d
def twin_bases(s):
    """Either side with a twin is put first, with equal rows 012."""
    rows=[sum(1<<i for i in a) for a in combinations(range(s),3)]
    for tail in combinations_with_replacement(rows,s-2):
        v=(7,7)+tail
        if all(sum(y>>i&1 for y in v)==3 for i in range(s)):yield v
def support_sets(r,s):
    # In a row basis the s columns of a twin-free graph remain distinct.
    # Permute the basis so that the singleton columns come first.
    for threes in range(s+1):
        ones=2*s-3*r+threes;twos=s-ones-threes
        if not (0<=ones<=r and 0<=twos<=r*(r-1)//2):continue
        pool=[p for size in (2,3) for p in combinations(range(r),size)]
        caps=[3-int(i<ones) for i in range(r)]
        def rec(a,b,prev,cols):
            if a+b==0:
                assert not any(caps);yield cols;return
            w=2 if a else 3
            if any(c>a+b for c in caps):return
            for i in range(prev,len(pool)):
                e=pool[i]
                if len(e)!=w or not all(caps[j] for j in e):continue
                for j in e:caps[j]-=1
                yield from rec(a-int(w==2),b-int(w==3),i+1,cols+[e])
                for j in e:caps[j]+=1
        yield from rec(twos,threes,0,[(i,) for i in range(ones)])
def completions(rows,s):
    span=[0]
    for r in rows:
        if r in span:return
        span.extend([v^r for v in span])
    others=[v for v in span if v.bit_count()==3 and v not in rows]
    caps=[3-sum(v>>i&1 for v in rows) for i in range(s)]
    if len(others)<s-len(rows):return
    def rec(chosen,prev):
        missing=s-len(rows)-len(chosen)
        if not missing:yield tuple(rows+chosen);return
        if max(caps)>missing:return
        for i in range(prev,len(others)-missing+1):
            r=others[i]
            cols=[j for j in range(s) if (r>>j)&1]
            if any(caps[j]==0 for j in cols):continue
            for j in cols:caps[j]-=1
            yield from rec(chosen+[r],i+1)
            for j in cols:caps[j]+=1
    yield from rec([],0)
def graph(m):
    p=len(m)
    return nx.Graph((int(i),p+int(j)) for i,j in np.argwhere(m))
def enumerate_classes():
    refs={'a3_0','a6_3','a6_5','a7_10','a9_28','g7_0','g10_1'}
    specs=read(OUT/'projections.json')
    fam={name:graph(base(specs[name])) for name in refs}
    report=[];seen=set()
    def check(s,rows,twin,stats):
        A=np.array([[(w>>j)&1 for j in range(s)] for w in rows],np.uint8)
        assert (A.sum(0)==3).all() and (A.sum(1)==3).all()
        g=graph(A)
        if not nx.is_connected(g):return
        u=(len(kernel(A))+1).bit_length()-1
        if not u or not list(bounds(s,u,twin)):return
        if twin:assert s==3 or u<=s//2
        else:assert len(set(map(bytes,A)))==len(set(map(bytes,A.T)))==s
        opt=[k for k,h in fam.items() if len(h)==2*s and nx.is_isomorphic(g,h)]
        if len(opt)!=1:raise ValueError((s,u,twin,rows,opt))
        seen.add(opt[0]);stats[opt[0]]+=1
    for s in range(3,18):
        if list(bounds(s,2 if s==3 else s//2,True)):
            assert s<=6
            stats=Counter()
            for rows in twin_bases(s):stats['tested']+=1;check(s,rows,True,stats)
            report.append((s,'twins',0,dict(stats)))
        for r in range((s+1)//2,s):
            if not list(bounds(s,s-r,False)):continue
            stats=Counter()
            for cols in support_sets(r,s):
                stats['basis_shapes']+=1
                rows=[sum(1<<j for j,U in enumerate(cols) if i in U) for i in range(r)]
                for z in completions(rows,s):
                    stats['completions']+=1
                    check(s,z,False,stats)
            report.append((s,'distinct',r,dict(stats)))
    assert seen==refs,seen
    return report
if __name__=='__main__':
    t=time.monotonic();cases=enumerate_classes()
    for v in cases:print(v)
    print(time.monotonic()-t)
    put(OUT/'classes.json',cases)
