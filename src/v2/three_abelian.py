"""Complete the three-row masks over finite abelian covering groups.

A surjective assignment of m Smith coordinates has kernel a sublattice
of Z^m of index L containing each torsion relation. Its upper triangular
column HNF is unique. Use the adjugate divided by L for membership.
"""
from three_rank import *
from cubic_upper import support
from concurrent.futures import ThreadPoolExecutor

def divisors(n):
    return [i for i in range(1,n+1) if n%i==0]

@lru_cache(None)
def lattices(m,L):
    assert m in (2,3)
    a=[];b=[]
    for u in divisors(L):
        for v in divisors(L//u):
            w=L//(u*v)
            if m==2 and w!=1:continue
            if m==2:
                h=np.zeros((u,2,2),int)
                h[:,0,1]=np.arange(u)
                h[:,0,0]=u;h[:,1,1]=v
                adj=h[:,::-1,::-1].transpose(0,2,1).copy()
                adj[:,0,1]*=-1
            else:
                h=np.zeros((u*u*v,3,3),int)
                x,y,z=np.indices((u,u,v)).reshape(3,-1)
                h[:,0,1]=x;h[:,0,2]=y;h[:,1,2]=z
                h[:,0,0]=u;h[:,1,1]=v;h[:,2,2]=w
                adj=np.zeros_like(h)
                adj[:,0,0]=v*w;adj[:,1,1]=u*w;adj[:,2,2]=u*v
                adj[:,0,1]=-x*w;adj[:,1,2]=-z*u;adj[:,0,2]=x*z-y*v
            assert ((h@adj)==np.eye(m,dtype=int)*L).all()
            a.append(h);b.append(adj)
    return np.concatenate(a),np.concatenate(b)

@lru_cache(None)
def lifts(diag,L):
    m=len(diag);h,adj=lattices(m,L)
    ok=(((adj*np.array(diag))%L)==0).all(axis=(1,2))
    cyc=np.gcd.reduce(adj,axis=(1,2))==1
    # Independent count including non-coprime torsion constraints.
    assert int((ok&cyc).sum())==len(projective(L,tuple(gcd(L,d) for d in diag)))
    a=ok&~cyc
    return h[a],adj[a]

def build(t,L,h):
    """Use coset representatives mod the triangular column basis."""
    f=family()[t];e=template(f['i'])
    H=np.array(h);m=len(H)
    dims=np.diag(H)
    assert prod(dims)==L
    r=np.indices(tuple(dims)).reshape(m,L)
    b=np.array(f['basis'])[:,:,None]+r[None]
    for j in reversed(range(m)):
        b-=H[:,j][None,:,None]*(b[:,j:j+1]//dims[j])
    idx=np.ravel_multi_index(tuple(b.transpose(1,0,2)),dims)
    x=np.zeros((6*L,6*L),np.uint8)
    for (i,j),z in zip(e,idx):
        x[i*L+z,j*L+np.arange(L)]^=1
    assert (x.sum(1)==5).all() and (x.sum(0)==5).all()
    return x[:3*L],x[3*L:]

@lru_cache(None)
def forms(t):
    f=family()[t];e=template(f['i']);V=np.array(f['basis'])
    return (np.array(list(bad(e)))@V).T,np.stack([companion(e,V,i)[0] for i in (0,1)]).T

@lru_cache(None)
def thinforms(t):
    f=family()[t];e=template(f['i']);V=np.array(f['basis'])
    return np.vstack([np.vstack(companion(e,V,j)) for j in (0,1)])

@lru_cache(None)
def members(dims):
    return np.indices(dims).reshape(len(dims),-1)

def thinrank(t,L,H):
    # Eliminate the two path rows in each triangle. The one remaining
    # function on G obeys one translation equality and three trinomials.
    dims=tuple(np.diag(H))
    b=thinforms(t)[:,:,None]+members(dims)[None]
    for j in reversed(range(len(dims))):
        b-=H[:,j][None,:,None]*(b[:,j:j+1]//dims[j])
    idx=np.ravel_multi_index(tuple(b.transpose(1,0,2)),dims)
    out=[]
    for s in range(2):
        a,b,c,d,e,f,g=idx[7*s:7*s+7].tolist()
        piv={}
        for j in range(L):
            u=1<<j
            for v in (u^(1<<a[j]),u^(1<<b[j])^(1<<c[j]),u^(1<<d[j])^(1<<e[j]),u^(1<<f[j])^(1<<g[j])):
                while v:
                    i=v.bit_length()
                    if i not in piv:
                        piv[i]=v
                        break
                    v^=piv[i]
        out.append(L-len(piv))
    return out

def screen(t,L,check=False):
    h,a=lifts(tuple(family()[t]['diag']),L)
    stats=Counter(primitive=len(h));rows=[]
    if not len(h):return stats,rows
    B,C=forms(t)
    ok=((a@B)%L!=0).any(axis=1).all(axis=1)
    h=h[ok];a=a[ok]
    stats['simple']=len(h)
    r=np.gcd(L,np.gcd.reduce(a@C,axis=1))
    # At least one row relation requires a non-power-of-two orbit count.
    # Each nontrivial logical on the longer component count has weight
    # 3L/max(r), so we can reject values below 12 before any rank calls.
    viable=((r&(r-1))!=0).any(axis=1)&(r.max(axis=1)*12<=3*L)
    stats['inspect']=int(viable.sum())
    live=np.flatnonzero(viable)
    for order,j in enumerate(live):
        null=thinrank(t,L,h[j])
        if check and order in (0,len(live)-1):
            x,z=build(t,L,h[j])
            assert not (x@z.T%2).any()
            assert null==[len(y)-gf2_rank(y) for y in (x,z)]
        assert all(v<=g for v,g in zip(null,r[j]))
        k=sum(null)
        if not k:continue
        assert k>=2
        stats['positive']+=1
        g=int(goals()[6*L,k])
        if r[j].max()*g>3*L:continue
        rows.append([t,L,h[j].tolist(),k,g,null,r[j].tolist()])
        stats['consider']+=1
    return stats,rows

def batch_ab(save=False,check=False):
    data=[];budget=[];ts=time.monotonic()
    for t,f in enumerate(family()):
        counts=Counter()
        for L in range(17,71):
            st,rows=screen(t,L,check)
            counts+=st;data.extend(rows)
        budget.append(dict(t=t,**counts))
        print('abelian',t,dict(counts),round(time.monotonic()-ts,1),flush=True)
    print('total',len(data),Counter(v[3]for v in data),flush=True)
    path=D/'budget-ab.json'
    if save:put(path,budget)
    else:assert read(path)==budget
    return data

def trial(row):
    t,L,h,k,g,_,_=row
    x,z=build(t,L,h)
    words=[]
    for key in 'XZ':
        ans=solve(x,z,key,timeout=600)
        assert ans['k']==k
        words.append(sorted(ans['witness']))
        if len(words[-1])<g:break
    return words

def work(save=False,check=False,workers=2,preview=False):
    data=batch_ab(save,check)
    if preview:return
    path=D/'ab-short.jsonl'
    if save:
        start=0
        if path.exists():
            for j,line in enumerate(path.open()):
                assert json.loads(line)[0]==data[j]
                start=j+1
        with ThreadPoolExecutor(workers)as pool,path.open('a')as fp:
            for i,a in enumerate(pool.map(trial,data[start:]),start):
                r=data[i]
                print(json.dumps([r,a],separators=(',',':')),file=fp,flush=True)
                if min(map(len,a))>=r[4]:print('QUALIFIES',r,list(map(len,a)),flush=True)
                if i%250==249:print('tested',i+1,len(data),flush=True)
    hist=Counter()
    for row,(rec,words) in zip(data,map(json.loads,path.open()),strict=True):
        assert row==rec and 1<=len(words)<=2
        x,z=build(*row[:3])
        for v,(c,s) in zip(words,[(z,x),(x,z)]):support(c,s,v)
        d=min(map(len,words))
        assert d<row[4],(row,d)
        hist[row[3],d]+=1
    print('PASS abelian',sorted(hist.items()),flush=True)

if __name__=='__main__':work('save'in sys.argv,'check'in sys.argv,preview='preview'in sys.argv)
