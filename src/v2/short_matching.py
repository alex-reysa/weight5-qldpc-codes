"""A six-word certificate that the shortest-span bare clock loses distance.
This check uses physical incidences only. No periodicity or SAT is needed.
"""
from hybrid import case,PEAK,DIR,read,support
from collections import defaultdict

def direct(k):
    doc,C,S,L,m,sites,_=case(PEAK,k)
    assert doc['d']==22 and L==22 and m==198
    records=read(DIR/PEAK/'arbitrary-matching.json')[k]
    assert len(records)==3
    # A pair in the cubic half is installed iff its third site is
    # the incidence chosen at the extremal cubic tick of this check.
    edge={};adj=defaultdict(set)
    offset=0 if k=='X' else m
    for i,s in enumerate(sites):
        tri={v for j,h in s.items()if j!=-1 for v in h}
        assert len(tri)==3 and all(offset<=v<offset+m for v in tri)
        for j,h in s.items():
            if j==-1:continue
            u,=tri.difference(h)
            assert (u-offset)//L==j and h not in edge
            edge[h]=(i,u);adj[u].add(i)
    assert len(edge)==3*m and len(adj)==m and all(len(w)==3 for w in adj.values())
    first=[];forbidden=set()
    for a,h in records[:2]:
        assert (len(a),len(h))==(14,4)
        for t in range(L):
            def shift(u):return u//L*L+(u+t)%L
            word=[shift(u)for u in a]
            for v in h:
                e=tuple(sorted(map(shift,v)))
                forbidden.add(edge[e]);word.extend(e)
            assert len(word)==len(set(word))==22
            support(C,S,word)
        first.append(sorted({(i//L,(u-offset)//L) for i,u in (edge[tuple(v)]for v in h)}))
    # Every cubic site must be covered once. If it has just one possible
    # partner the associated physical check must install the other pair.
    forced=set()
    for u,neighbors in adj.items():
        options={(i,u)for i in neighbors}-forbidden
        assert options
        if len(options)==1:forced.update(options)
    assert len({i for i,u in forced})==len(forced)==L
    a,h=records[-1];word=set(a);used=0
    for v in h:
        used+=int(edge[tuple(v)] in forced)
        word.symmetric_difference_update(v)
    support(C,S,sorted(word))
    cost=len(a)+2*len(h)-used
    bundle={(i//L,(u-offset)//L)for i,u in forced}
    assert len(forbidden)==4*L and len(bundle)==1 and cost<22
    return first,sorted(bundle)[0],(len(a),len(h),used,cost)
def verify():
    assert direct('X')==([[(0,1),(7,3)],[(1,1),(5,4)]],(3,1),(16,4,4,20))
    assert direct('Z')==([[(1,1),(7,7)],[(2,4),(3,7)]],(5,7),(11,9,8,21))
    print('PASS six words, no symmetry imposed, 396 seven-slot bare upper bound 21 in both memories',flush=True)


def mask():
    from pulse_min import N
    from physical_pairs import replay
    for k in 'XZ':replay(N,k,16)
    a,h=read(DIR/N/'physical_16_X.json')['words'][0]
    d,C,S,L,m,sites,_=case(N,'X')
    assert a==[29,40,51,57,95,105,124,155,167,189,250]
    assert [tuple(t)for t in h]==[sites[i][-1]for i in (6,86,104,123)]
    assert h==[[126,132],[206,212],[224,230],[243,249]]
    w=a+[i for q in h for i in q];assert len(w)==len(set(w))==19
    support(C,S,w)
    print('PASS 252 single physical word, four fixed cycle pairs, cost 15',flush=True)

def tight378():
    import numpy as np
    from hybrid import NEXT
    from physical_pairs import check_full
    from hybrid_orbit import permute
    q=read(DIR/NEXT/'uniform_free_21_X.json')
    assert (q['n'],q['k'],q['g'],q['perfect'])==(NEXT,'X',21,True)
    a=q['words']
    assert len(a)==70
    # Simultaneously translating the sites and the checks preserves
    # the CSS syndrome map, both row spaces, and the cycle/cubic split.
    _,C,S,L,m,links,_=case(NEXT,'X')
    pi=np.arange(2*m);pi=pi//L*L+(pi+1)%L
    for A in C,S:assert np.array_equal(A,A[pi[:m]][:,pi])
    assert check_full(NEXT,'X',a,21,True,'cadical195')==5880
    assert check_full(NEXT,'X',a,21,True,'g4')==5880
    # A tested CSS duality maps rows to rows of the opposite type and
    # swaps the two halves. Verify that it transports the hooks too.
    rho=next(x for flip,x in permute(NEXT)if flip)
    assert (rho[:m]>=m).all() and (rho[m:]<m).all()
    zlinks=case(NEXT,'Z')[5]
    def parts(v):return {frozenset([tuple(sorted(x))for x in q.values()]):tuple(sorted(q[-1]))for q in v}
    assert parts([{j:[int(rho[t])for t in h] for j,h in z.items()}for z in links])==parts(zlinks)
    print('PASS 378, 70 physical logicals exclude 21 for both seven-slot matchings',flush=True)

if __name__=='__main__':verify();mask();tight378()
