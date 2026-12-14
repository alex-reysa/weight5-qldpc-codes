"""Finite proof for the remaining cubic cyclic products with doubled incidences."""
from multi_finish import *
from collections import Counter
def winding(L):
    # For every step size below the unit support cut-off, verify the two
    # incipient vertical chains in F2, including the twist for odd j.
    z=np.arange(-L-1,L)
    for j in range(1,L//2+1):
        f=(j*z//L)%2;h=f[1:]^f[:-1]
        assert np.array_equal(f[L:2*L],f[:L]^(j&1))
        assert np.array_equal(h[:L],h[L:]) and sum(h[L:])==j
        I=np.arange(L)[None,:]+L+1;distance=np.arange(1,L//2+1)[:,None]
        v=f[I]^f[I-distance]
        assert np.array_equal(v^np.roll(v,1,axis=1),h[I-1]^h[I-1-distance])
        residual=(j*distance[:,0])%(2*L)
        assert np.array_equal(np.minimum(residual,2*L-residual),v.sum(1))
        if j%2==0:assert np.array_equal(v,f[I]^np.take(f[L+1:],(I-L-1-distance)%L))
def chain_bounds(m,L,g):
    # Star at each end. Every branch has two double edges with a single
    # edge between, and a single edge at either end.
    w=np.flatnonzero((m==1).sum(1)==3);v=np.flatnonzero((m==1).sum(0)==3)
    assert len(w)==len(v)==1
    start=w[0];finish=v[0]
    branches=[]
    for j in np.flatnonzero(m[start]):
        if j==finish:continue
        r,=np.flatnonzero(m[:,j]==2);p,=np.flatnonzero(m[r]==1)
        t,=np.flatnonzero(m[:,p]==2);assert m[t,finish]==1
        branches.append((j,r,p,t))
    assert len(branches)in (2,3) and 2*len(branches)+1==len(m)
    assert all(len(set(group))==len(branches) for group in zip(*branches))
    # The one-site bounds at either end force every displacement >= lo.
    lo=g-2-L//2
    assert 0<lo<=L//2
    cap=max(6+2*((L-a-b)+abs(a-b))for a in range(lo,1+L//2) for b in range(lo,1+L//2))
    assert cap<g
    return int(cap)
def final_cases(summary):
    table=[]
    for name,d in sorted(summary.items()):
        m=np.array(d[-2],np.uint8);s,k=m.shape[0],d[1]
        assert info(m%2)[0]==k
        for L in d[-1]:
            g=gate(s,k,L)
            if name in ('4664','8091'):
                # One unclipped K4 projection suffices. Check all its residues.
                opts=[(graph,masks)for graph,masks,T in qforms(m)if len(set(graph))==6 and all(a!=b for a,b in graph)]
                assert opts
                cap=min(int(bound(G,mask,L).max())for G,mask in opts)
                assert cap<g
            else:cap=chain_bounds(m,L,g)
            table.append((int(name),L,g,cap))
    return table
def verify_multiple(save=False):
    for L in range(12,71):winding(L)
    v=full();p=D/'multi-classes.json'
    assert json.loads(p.read_text())==v
    summary,choices=filter_all(v)
    seen=compare(choices)
    assert len(seen)==len(choices)==17
    finish=final_cases(json.loads((D/'double-filters.json').read_text()))
    result=dict(by_rank=summary,final=finish)
    p=D/'cubic/multiple.json'
    if save:p.write_text(json.dumps(result,indent=1)+'\n')
    assert json.loads(p.read_text())==json.loads(json.dumps(result))
    tallies=sum([r[-1] for r in summary],Counter())
    print('PASS cubic with parallel incidences',sum(len(u)for u in v.values()),tallies,finish,flush=True)
if __name__=='__main__':verify_multiple('save'in sys.argv)
