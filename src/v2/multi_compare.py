"""Independent spot check of the parity-basis enumerator against genbg through 10."""
from multiclass import *
def signature(m):
    # Neighbourhood invariants do not identify classes. A full
    # edge-colour-preserving isomorphism check confirms each match.
    a=link(m)
    d=dict(a.degree())
    q=tuple(sorted(tuple(sorted(d[j]for j in a[u]))for u in a))
    return q,a
def check():
    bins=defaultdict(list);total=0;used=set()
    for idx,m,k,multi in cases():
        if not multi:continue
        s=len(m)
        if not any(gate(s,k,L)<=min(L,2+2*L//3 if triple(m)else L) for L in range(12,210//s+1)):continue
        total+=1
        t,g=signature(m)
        if any(same(g,a)for i,a in bins[t]):continue
        bins[t].append((idx,g))
    ids={i for row in bins.values()for i,a in row}
    n=0;book=json.loads((D/'multi-classes.json').read_text())
    for s,r,gs in ranges():
        if s>10:continue
        for rows in book[f'{s}-{r}']:
            for m in restore(np.array(rows,np.uint8)):
                n+=1
                t,g=signature(m)
                i,=[j for j,a in bins[t] if same(g,a)]
                used.add(i)
    assert ids==used,(ids-used,used-ids)
    print('AGREE',total,n,len(used))
if __name__=='__main__':check()
