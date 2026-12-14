"""Fast witness replay on the entire saved sample of the 3-by-3 product.
The two logical coordinates are a horizontal parity and the vertical
cokernel after integrating the horizontal boundary on each cycle.
"""
from leaf_records import *
def upper(row,k,w):
    L,g,a,b,c,d=row
    assert 0<=min(w)<=max(w)<6*L and len(w)==len(set(w))
    cells=[0]*6
    for i in w:cells[i//L]|=1<<(i%L)
    m=(1<<L)-1
    def r(q,v):
        t=v%L
        return ((q<<t)&m)|(q>>(L-t))
    if k=='X':
        v,h=cells[:3],cells[3:];st=-1
        def proj(x,y,z):
            return x^y^r(y,-a),x^z^r(z,-b),x^r(y,-c)^r(z,-d)
    else:
        h,v=cells[:3],cells[3:];st=1
        def proj(x,y,z):
            return x^y^z,x^r(x,a)^r(z,c),y^r(y,b)^r(z,d)
    assert proj(*h)==tuple(t^r(t,st) for t in v)
    if any(x.bit_count()%2 for x in h):return 'horizontal'
    def integrate(q):
        # Inclusive prefix XOR, corrected for opposite orientations.
        x=q;s=1
        while s<L:
            x^=(x<<s)&m
            s*=2
        if st==-1:x=r(x,1)
        assert x^r(x,st)==q
        return x
    z=[x^y for x,y in zip(v,proj(*map(integrate,h)))]
    assert set(z)<={0,m}
    assert (z[0]^z[1]if k=='X'else z[1]^z[2])==m
    return 'vertical'
def replay(save=False,partial=False):
    seen={};tagged=collections.Counter();classes=collections.Counter();requested=set()
    for f in sorted(D.glob('stratum-*.jsonl')):
        rec=read(f.with_suffix('.json'))
        want=set(select(rec['tag'],rec['count'],rec['lo'],rec['hi']))
        requested.update(want)
        used=set()
        for r in map(json.loads,f.open()):
            row=tuple(r['row'])
            assert row in want and row not in used
            used.add(row)
            assert r['ds']==list(map(len,r['ws']))
            for k,w in zip('XZ',r['ws']):classes[upper(row,k,w)]+=1
            assert len(r['ds'])==1+(r['ds'][0]>=row[1])
            if len(r['ds'])==2:assert r['ds'][0]==r['ds'][1]
            assert seen.setdefault(row,r['ds'])==r['ds']
        tagged[rec['tag']]=len(used)
    if not partial:
        assert set(seen)==requested
        source=set(parse())
        assert requested<=source
    result=dict(unique=len(seen),two_sectors=sum(len(q)==2 for q in seen.values()),logs=dict(tagged),witnesses=dict(classes))
    print(result,flush=True)
    if not partial:
        report=D/'screen.json'
        if save:put(report,result)
        assert read(report)==result
    return result
if __name__=='__main__':replay('save'in sys.argv,'partial'in sys.argv)
