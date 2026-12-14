"""Complete the finite score bound for all irregular parity matchings."""
from leaf_finish import *
import json
import leaf_components
D2=np.array([[1,2],[2,0]],np.uint8)
D5=np.array([[1,1,0,0,0],[0,0,1,2,0],[0,0,1,0,2],[2,0,0,1,0],[0,2,0,0,1]],np.uint8)
def chain(m,L,g):
    # Every doubled pair is unordered. Call its shorter gap a or b.
    # Two copies of the connecting horizontal site turn the two hits
    # into the four corners 0,a,b,a+b, allowing diagonal pairing.
    assert np.array_equal(m,D2)or np.array_equal(m,D5)
    p=2 if len(m)==2 else 5
    assert gf2_rank(m%2)==p-1
    r=1 if p==2 else 2
    lo=g-r-(r-1)*(L//2)
    assert lo>=0 and 3*r+r*(L-2*lo)<g
    a=np.arange(lo,L//2+1);b=a[:,None]
    z=abs(a-b)+np.minimum(a+b,L-a-b)
    assert np.all(z<=L-2*lo)
    # Explicitly check the parity requirement on both projected ends.
    for y in (m,m.T):
        sites=[0,1]if r==2 else [1]
        if y is not m and r==2:sites=[1,2]
        assert not (y[:,sites].sum(1)%2).any()

def verify(save=False):
    trace=Counter()
    book=leaf_components.basis(save)
    trace['shapes']=len(book);trace['components']=sum(len(q[-1])for q in book)
    v=parts(book);trace['local']=len(v)
    v=better(v);trace['winding']=len(v)
    a=list(complete(loadparts(v),trace))
    grouped=classify(a)
    trace['representatives']=len(grouped)
    reports=[]
    for zero in (False,True):
        todo=grouped if not zero else [(m,gates(gf2_rank(m%2),sum(m.shape),True))for m in connected_zero()]
        for m,ls in todo:
            remain=local(m,ls)
            if remain:
                alt=D2 if zero else D5
                assert nx.is_isomorphic(graph(m),graph(alt),edge_match=nx.isomorphism.categorical_edge_match('weight',0))
                for L,g in remain:chain(alt,L,g)
            reports.append(dict(isolates=zero,m=m.tolist(),lengths=ls,diagonal=remain))
    trace['diagonal']=sum(len(w['diagonal'])for w in reports)
    print('PASS irregular parallel incidences',trace,flush=True)
    proof=dict(counts=trace,residual=reports)
    if save:put(D/'proof.json',proof)
    assert json.loads(json.dumps(proof))==read(D/'proof.json')
    assert (trace['components'],trace['irregular'],trace['diagonal'])==(34826,168,67)
if __name__=='__main__':verify('save'in sys.argv)
