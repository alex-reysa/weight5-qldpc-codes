"""Replay the masked-CPM argument on the displayed stabilizer matrices."""
from codes import *
from mask_structure import cycles,forms
from collections import Counter
def audit_mask(doc):
    sp=doc['spec'];assert sp['family']=='masked'
    x,z,_=construct(sp);L=sp['L'];mx=sp['mx'];mz=sp['mz']
    assert doc['n']==L*sp['cols'] and mx+mz==sp['cols']
    assert np.all(np.vstack((x,z)).sum(1)==5) and np.all(x.sum(0)+z.sum(0)==5)
    groups=[]
    for C,key,m in [(x,'ex',mx),(z,'ez',mz)]:
        rows=[{}for _ in range(m)]
        for i,j,r in sp[key]:
            assert 0<=r<L and 0<=j<sp['cols'] and j not in rows[i]
            rows[i][j]=r
        assert all(len(row)==5 for row in rows)
        overlap=C@C.T
        np.fill_diagonal(overlap,0)
        assert overlap.max()<=1
        groups.append(rows)
    dist=Counter()
    for a in groups[0]:
        for b in groups[1]:
            c=Counter((a[j]-b[j])%L for j in a.keys()&b.keys())
            assert all(m%2==0 for m in c.values())
            dist[sum(c.values())]+=1
    assert set(dist)<={0,2,4} and not (x@z.T%2).any()
    f=forms(x,z)
    if doc['name']in ('mask_126_4_12','mask_144_4_13'):
        # A row of an incidence block of a sum of shifts has constant weight.
        # The two degree-two submatrices intrinsically pick out its row and column cycles.
        H=np.flatnonzero(x.sum(0)==3);V=np.flatnonzero(z.sum(0)==3)
        B=x[:,V];D=z[:,H].T
        bad=[(i,j)for i,(I,w)in enumerate(cycles(B))for j,(J,k)in enumerate(cycles(D)) if
             len(set(x[:,H][np.ix_(I,J)].sum(1)))>1]
        assert len(bad)==6 and f['reason']=='blocks' and f['no_orient']==6
        assert f['cycles']==[[doc['n']//6]*3]*2
        # The transposed presentation has the same obstruction in the other direction.
        assert forms(z,x)['reason']=='blocks'
    return groups,dict(dist),f
if __name__=='__main__':
    for p in sorted((OUT/'codes').glob('mask*json')):
        print(p.name,audit_mask(read(p))[1:])
