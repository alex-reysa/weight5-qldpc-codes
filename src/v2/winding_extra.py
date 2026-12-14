"""Additional site pairs mixed into projected words for the residual cases."""
from winding import *
from completions import gauge

def match(seq):
    if not seq:yield [];return
    a=seq[0]
    for j in range(1,len(seq)):
        for tail in match(seq[1:j]+seq[j+1:]):
            yield [(a,seq[j])]+tail
def patterns(m,amount=1):
    E,V=edge_ids(m)
    Z=np.zeros(m.shape+(len(V),),int)
    for j,p in enumerate(V):Z[*E[p],j]=1
    for b,C in ((m,Z),(m.T,Z.transpose(1,0,2))):
        for a in kernel(b):
            v=[i for i in range(b.shape[1])if a>>i&1]
            if len(v)>5:continue
            for more in itertools.combinations_with_replacement(range(len(b.T)),amount):
                q=v+list(more)*2
                for pairs in itertools.product(*(match(np.flatnonzero(row).tolist())for row in b[:,q])):
                    h=[(p,r,i) for i,row in enumerate(pairs)for p,r in row]
                    if any(q[p]==q[r] for p,r,i in h):continue
                    D=np.array([C[i,q[r]]-C[i,q[p]] for p,r,i in h])
                    yield len(q),tuple((p,r)for p,r,i in h),D

def tests(m,amount=1):
    got=set()
    for w,p,D in patterns(m,amount):
        G=gauge(p,w)
        if G is None or not len(G):continue
        H=G@D
        S=tuple(sorted({min(tuple(a.tolist()),tuple(-a))for a in G.T if any(a)}))
        r=(w,S,tuple(map(tuple,H.tolist())))
        if r not in got:
            got.add(r);yield w,S,H
def filter_more(x,m,L,g,amount=1):
    if not len(x):return x
    for i,(w,S,H) in enumerate(tests(m,amount)):
        assert L*int(np.abs(H).sum(1).max())<32767
        z=H.astype(np.int16)@x.T%L
        if len(H)<=3:
            t=dist(S,L)[tuple(z)]
        else:t=np.minimum(z,L-z).sum(0)
        x=x[t>=g-w]
        if not len(x):break
    return x
def trial():
    for graph,m,ls in rough(preview()):
        if len(m) not in [5,7]:continue
        for L,g in ls[-1:]:
            x=lifts(m,L,g)
            if not len(x):continue
            y=filter_more(x,m,L,g)
            print(graph,L,g,'tests',len(list(tests(m))),len(x),len(y),flush=True)
            if len(y):print('extra 2',len(filter_more(y,m,L,g,2)),flush=True)
if __name__=='__main__':trial()

def rays(x,m,L,g,amount=1):
    for w,S,H in tests(m,amount):
        if not len(x):break
        y=H@x.T%L
        for a in S:
            d=np.flatnonzero(a)
            if len(d)<2:continue
            # Take any one non-chord generator, then use identity columns.
            for h in d:
                z=(y-np.outer(a,y[h]*a[h]))%L
                n=np.minimum(z,L-z).sum(0)+np.minimum(y[h],L-y[h])
                keep=n>=g-w
                if not keep.all():
                    x=x[keep];y=y[:,keep]
                    if not len(x):return x
    return x
def summary(col):
    for graph,m,ls in rough(col):
        for L,g in ls:
            x=lifts(m,L,g);a=x;b=x
            if len(x):
                a=filter_more(x,m,L,g)
                b=rays(a,m,L,g)
            c=b
            if len(b):c=rays(filter_more(b,m,L,g,2),m,L,g,2)
            print(graph,L,g,len(x),len(a),len(b),len(c),flush=True)
            yield (graph,m,L,g,[len(x),len(a),len(b)],c)
