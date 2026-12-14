"""Use translated semicircles and complement the three chord intervals.
The search needs only one short placement per rejected residue. The checker
directly evaluates those costs from the six pairs of binary interval words.
"""
from colour_search import *
import json
def poles(L,a):
    start=(a+1)//2;end=(a+L+1)//2
    return start%L,end%L
def word0(L,t,c,u):
    i,j=poles(L,t)
    a=(i+u+(i%3==c))%L
    b=(j+u+(j%3==c))%L
    return sum(1<<((a+v)%L)for v in range((b-a)%L))
@lru_cache(4000)
def costs0(L,e,f,q):
    a=np.array([word0(L,i,e,0)for i in range(2*L)],dtype=np.uint32)
    b=np.array([word0(L,i,f,q)for i in range(2*L)],dtype=np.uint32)
    return np.bitwise_count(a[:,None]^b).astype(np.int16)

def model(L,c,k,x,y,z):
    C=angular(3,np.asarray([[b-1,a]for a,b in P]),c)
    r=(1-2*((k>>np.arange(5,-1,-1))&1))-C[:,1]+C[:,0]
    r[3:]+=3*np.array([x,y,z])
    return [(int(a),int(b),int(u%L))for (a,b),u in zip(C,r)]

def proof(L,key,a):
    # One legal chord complement set is enough, optimizing over it is cheap.
    t=a[:4];b=a[4]
    assert 1<=b<=7 and all(0<=u<2*L for u in t)
    total=8
    for j,((i,h),(c,d,r)) in enumerate(zip(P,model(L,*key))):
        A=word0(L,t[i],c,0);B1=word0(L,t[h],d,r)
        if j>=3 and (b>>(j-3))&1:B1^=(1<<L)-1
        total+=(A^B1).bit_count()
    return total
@lru_cache(1024)
def lists(L,h,i,items):
    cost=[costs0(L,*t)[i] for t in items]
    z=cost[0][:,None,None]+cost[1][None,:,None]+cost[2][None,None,:]
    sites=np.nonzero(z<h)
    return sites,z[sites]
def find(L,key,g):
    rows=model(L,*key)
    a,b,c=[costs0(L,*w) for w in rows[3:]]
    for t in range(6):
        (x,y,z),initial=lists(L,g-8,t,tuple(rows[:3]))
        if not len(x):continue
        Q=np.array([a[x,y],b[x,z],c[y,z]])
        gain=L-2*Q
        best=np.minimum(gain,0).sum(0)+np.maximum(gain.min(0),0)
        total=initial+Q.sum(0)+best+8
        if total.min()>=g:continue
        j=total.argmin()
        flips=sum(1<<k for k in range(3)if gain[k,j]<0)or 1<<int(gain[:,j].argmin())
        result=[t,int(x[j]),int(y[j]),int(z[j]),flips]
        assert proof(L,key,result)==total[j]
        return result
def bounds(L,g,save=False):
    R=tables(L);assert L%2==1
    test=np.argwhere(R>=g)
    file=B/f'half_{L}_{g}.json'
    keylist=[tuple(map(int,r)) for r in test]
    if save:
        t=time.monotonic()
        res=[[list(k),find(L,k,g)]for k in keylist]
        print('half',L,g,len(test),len([k for k,v in res if v is None]),round(time.monotonic()-t,2),flush=True)
        put(file,res)
    R=R.copy()
    for q,(k,a)in zip(keylist,read(file),strict=True):
        assert list(q)==k
        if a is not None:
            R[q]=proof(L,q,a)
            assert R[q]<g
    print('half bound',L,g,Counter(R[R>=g].ravel().tolist()),flush=True)
    return R
def assemble(s,L,g,save=False):
    import colour_search as cs
    cur=cs.tables
    try:
        R=bounds(L,g,save)
        cs.tables=lambda h:R
        old=cs.B;cs.B=old/'half'
        return cs.search(s,L,g,save=save)
    finally:
        cs.tables=cur
        if 'old'in locals():cs.B=old
if __name__=='__main__':
    for a in sys.argv[1:]:assemble(*map(int,a.split('_')),True)
