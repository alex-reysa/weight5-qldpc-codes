"""Find short logicals that force flags for a chosen order, or forbid it."""
from hybrid import *
from bases import kernel
from itertools import product,combinations
from functools import lru_cache
def quartet_words(name,key,margin=2):
    doc,C,S,L,m,sets,M=case(name,key);r=m//L;sgn=1 if key=='Z'else -1
    offset=(key=='X')*m
    a=C[:,offset:offset+m]
    H=a.reshape(r,L,r,L).any((1,3))
    T=np.argmax(a[:,::L].reshape(r,L,r),axis=1)*sgn%L
    assert all(a[u*L+sgn*T[u,v]%L,v*L] for u,v in np.argwhere(H))
    z=np.indices((L,L,L)).reshape(3,-1)
    p=np.vstack((np.zeros(z.shape[1],int),z))
    for b in kernel(H):
        if b.bit_count()!=4:continue
        cols=np.array([j for j in range(r)if b>>j&1])
        cost=np.full(len(p[0]),4,int)
        rows=[]
        for i in range(r):
            q=np.flatnonzero(H[i,cols])
            if len(q)==0:continue
            assert len(q)==2
            a0,a1=q
            u=(p[a0]+T[i,cols[a0]])%L
            d=(p[a1]+T[i,cols[a1]]-u)%L
            cost+=np.minimum(d,L-d)
            rows.append((i,u,d))
        assert cost.min()>=doc['d']
        for j in np.flatnonzero(cost<=doc['d']+margin):
            site=(cols*L+offset+sgn*p[:,j]%L).tolist()
            for i,u,d in rows:
                hh=d[j] if 2*d[j]<=L else d[j]-L
                site.extend((m-offset+i*L+sgn*(u[j]+np.arange(min(hh,0),max(hh,0)))%L).tolist())
            assert len(site)==cost[j];support(C,S,site)
            yield sorted(site)

def inherited(name,key):
    d,C,S,L,m,sets,Ms=case(name,key)
    p=SCAN/name
    for row in read(p/f'cover_{key}.json')['witnesses']:
        if row:yield row
    for file in sorted((DIR/name/key).glob('*.json')):
        u=read(file)
        if u['d']<d['d']:yield u['support'],u['hooks']
def completion(name,key):
    d,C,S,L,m,sets,Ms=case(name,key)
    n=d['n'];words=set(tuple(w) for w in quartet_words(name,key))
    for a,h in inherited(name,key):
        w=set(a)
        for i,j in h:w.symmetric_difference_update([i,j])
        support(C,S,sorted(w))
        words.add(tuple(sorted(w)))
    return sorted(words,key=lambda q:(len(q),q))
def violations(name,key):
    d,C,S,L,m,sets,Ms=case(name,key)
    terms={tuple(v):(i//L,j)for i,o in enumerate(sets)for j,v in o.items()}
    bad={}
    def note(a,h):
        t=tuple(sorted(terms[tuple(q)] for q in h))
        if t not in bad or len(a)<len(bad[t][0]):bad[t]=[a,h]
    for a,h in inherited(name,key):note(a,h)
    for w in completion(name,key):
        # Any d+q word with q+1 disjoint available pairs is a violation.
        k=len(w)-d['d']+1
        edges=[e for e in combinations(w,2)if e in terms]
        def disjoint(suffix,need,chosen):
            if need==0:
                touched={i for e in chosen for i in e}
                note(sorted(set(w)-touched),chosen);return
            if len(suffix)<need:return
            if len({i for e in suffix for i in e})<2*need:return
            for j,e in enumerate(suffix[:len(suffix)-need+1]):
                disjoint([t for t in suffix[j+1:] if e[0] not in t and e[1] not in t],need-1,chosen+[e])
        disjoint(edges,k,[])
    return bad
def allchoices(M):
    r=len(M[0]);seen=set()
    for n in range(1,r+1):
        for m in M:
            for f in combinations(range(r),n):
                q=tuple(-2 if i in f else j for i,j in enumerate(m))
                if q not in seen:seen.add(q);yield q
@lru_cache(5)
def bank(name,key):
    d,C,S,L,m,sets,Ms=case(name,key)
    choices=np.array(list(allchoices(Ms)),np.int8)
    return choices
def recommend(name,key,printinfo=False):
    d,C,S,L,m,sets,Ms=case(name,key)
    u=violations(name,key);G=bank(name,key)
    q=np.ones(len(G),bool);v=np.zeros(len(G),int)
    for cls,(a,h)in u.items():
        idx=sum((G[:,i]==-2 if j<0 else G[:,i]!=j).astype(int)for i,j in cls)
        score=len(a)+len(h)+idx
        q&=score>=d['d']
        v+=(score==d['d'])
    best=G[q]
    score=v[q]
    f=(best==-2).sum(1)
    if printinfo:
        print('profile',name,key,len(G),len(u),len(best),Counter(f.tolist()),'min',int(f.min()),flush=True)
        print('first',Counter(t[0]for t in u if len(t)==1),flush=True)
    return best[np.lexsort((score,f))].tolist()
def go(name,key):
    d=load_doc(name)
    for i in range(125):
        opt=recommend(name,key,i%5==0)[0]
        ans=exercise(name,key,opt)
        if ans['d']==d['d']:
            print('FULL',name,key,opt,opt.count(-2),flush=True);break
if __name__=='__main__':
    args=[(n,k)for n in (PEAK,NEXT)for k in 'XZ']
    if 'run'in sys.argv:
        with ThreadPoolExecutor(4)as pool:list(pool.map(lambda a:go(*a),args))
    else:
        for a in args:print(recommend(*a,True)[:1])
