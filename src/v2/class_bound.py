"""Machine-checked part of the two finite score bounds. No solver or
database claim is used to discard a candidate in this replay."""
from cubic_upper import *
from check_parallel import run as parallel_replay
from fractions import Fraction
def verify_incidence():
    # If b>=a, a shortest path in the cycle lattice gives d^2 <= 2aL.
    # If b=a-1, a section aligned on the tree gives d <= a.
    for p in range(3,36):
        for a in range(2,p):
            b=p-a
            if b<a-1 or 2*b>3*a:continue
            score=Fraction(a,p) if b==a-1 else Fraction(2*a*(b-a+2),p)
            assert score<=Fraction(36,5)
            if p<=25:assert score<=Fraction(28,5)
def consistency():
    from quartet_forms import forms,get
    # Check that the voltage coordinates set to zero for the K4 screens
    # really form a tree. Also check the first three coordinates and all
    # trailing variable depths of the unimodular recursion.
    for s in [7,10]:
        u,v=get(s);ids,all_forms=forms(s)
        E=[(i,s+i) for i in range(s)]+[(p[i],s+i) for p in [u,v] for i in range(s) if i+(0 if p is u else s) not in ids]
        assert len(E)==2*s-1 and nx.is_tree(nx.Graph(E))
        iv,H,h=bound_classes.mats(s)
        assert h.min()==3 and sum(h==3)==1 and h.max()==s+1
        assert np.array_equal(H[h==3][0],np.eye(s+1)[:3])
        assert np.array_equal(H,all_forms@iv)
    # All retained pair libraries are complete for the twin case too.
    bins=defaultdict(set)
    for v in map(json.loads,open(OUT/'search/pair-bounds.jsonl')):
        bins[v['L']].add((v['a'],v['b']))
    for L,g in classify.bounds(6,3,True):assert bins[L]==set(complete3.representatives(L))
    # A left-kernel test of the possible added vertical relations in the
    # twin restriction. Its image can intersect the three fibres only in
    # the span of the all-one vector.
    m=classify.base(read(OUT/'search/projections.json')['a6_3'])
    pairs=0
    for h in [m,m.T]:
        for j,k in itertools.combinations(range(6),2):
            if not np.array_equal(h[:,j],h[:,k]):continue
            rows=h[:,j].nonzero()[0]
            allspan=set()
            for x in itertools.product([0,1],repeat=6):
                y=h@x%2
                if not np.delete(y,rows).any():allspan.add(tuple(y[rows]))
            assert allspan=={(0,0,0),(1,1,1)};pairs+=1
    assert pairs
    from parallel_run import gen
    assert set(gen())=={(name,L,g,0,1) for s,u,name in [(6,2,'a6_5'),(9,3,'a9_28')] for L,g in classify.bounds(s,u,False)}
def verify_all():
    start=time.monotonic();classification();consistency();verify_incidence()
    triple();quartets();report=parallel_replay()
    assert sum(v['counts']['sixes'] for v in report)==6762
    assert [(v['projection'],v['L'],v['reached_gate'])for v in report if v['reached_gate']]==[('a9_28',22,5)]
    # Compare to the certified attainers verified in verify_static.
    for n,k,d,Q in [(300,8,15,6),(396,6,22,Fraction(22,3))]:
        x=read(OUT/f'codes/qc_{n}_{k}_{d}.json')
        assert x['n']==n and x['k']==k and x['d']==d and Fraction(k*d*d,n)==Q
        spec=x['spec'];s=spec['a'];assert s==spec['b']
        assert x['weights']==x['degrees']=={'5':n} and len({(i,j)for i,j,t in spec['edges']})==3*s
        assert all(v['excluded_through']==d-1 for v in x['certification'].values())
    print('PASS cubic ceiling and rectangular bounds',round(time.monotonic()-start,2),'s',flush=True)
if __name__=='__main__':verify_all()
