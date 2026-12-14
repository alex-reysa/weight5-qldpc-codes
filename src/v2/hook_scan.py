"""Local exact sector optimization for five-layer direct-gate memories."""
from codes import *
from circuits import make
import bare,copy,time,itertools
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
SCAN=OUT/'circuit'/'search'
def load_doc(key):
    p=OUT/'codes'/(key+'.json')
    if not p.exists():p=OUT/'controls'/(key+'.json')
    if not p.exists():p=ROOT/'results'/(key+'.json')
    if not p.exists():p=ROOT/'results/runs'/(key+'.json')
    return read(p)
def bare_lr(doc,choice=(2,0)):
    x,z,s=make(doc,flagged=False)
    for a,j in zip('XZ',choice):
        for b in (0,1):
            g=s['gates'][a,b]
            if len(g)!=3:continue
            if b==0:g.append(g.pop(j))
            else:g.insert(0,g.pop(j))
    return x,z,s
def hook_distance(doc,mode,choice,key):
    x,z,sch=bare_lr(doc) if mode=='lr' else simultaneous(doc,choice)
    if mode=='lr':x,z,sch=bare_lr(doc,choice)
    ce,se,h=bare.extension(sch,z if key=='X' else x,x if key=='X' else z,key)
    a,b=(se,ce) if key=='X' else (ce,se)
    t=time.monotonic();res=solve(a,b,key,timeout=2400)
    return dict(mode=mode,choice=choice,key=key,d=res['exact_distance'],proof=res,seconds=time.monotonic()-t)
def simultaneous(doc,choice):
    x,z,s=make(doc,flagged=False);n=x.shape[1];m=n//2
    # H_X=[A B], H_Z=[B^T A^T]. Each perfect matching of A commutes
    # with each of B, as permutations. Reverse the ordered matchings on Z.
    assert np.array_equal(x[:,:m].T,z[:,m:]) and np.array_equal(x[:,m:].T,z[:,:m])
    a,b=x[:,:m],x[:,m:]
    assert a.sum(1).min()==3 and b.sum(1).min()==2
    from circuits import color
    b0=np.arange(m)
    if doc['spec']['family']=='cycle':
        L=doc['spec']['L'];b1=np.roll(b0.reshape(-1,L),-1,axis=1).ravel()
    else:
        # In the 2x2 presentation each half is a union of I and U matchings.
        h=m//2
        I=b0;swap=np.roll(I,h);diag=I.copy();diag[h:]=h+np.argmax(b[h:,h:],axis=0)
        b0=diag;b1=swap
    B=[b0,b1]
    assert all(b[u,np.arange(m)].all() for u in B)
    A=[b0.copy() for _ in range(3)]
    spec=doc['spec'];s0=spec['family']
    A[0]=np.arange(m)
    if s0=='cycle':
        for idx,edges in enumerate(np.array(spec['edges']).reshape(3,-1,3)):
            for i,j,t in edges:
                c=j*L+np.arange(L)
                A[idx][c]=i*L+(np.arange(L)+t)%L
    elif s0 in ['cyclic-CLP','two-orbit-CLP']:
        from lifts import lift
        for i,(pp,tt) in enumerate(zip([spec['p'],spec['q']],spec['shifts'])):
            A[i+1]=np.concatenate([np.array(lift(pp,tt,spec['r']))+u for u in [0,m//2]])
    elif s0=='CLP':
        for i,(u,v,w) in enumerate(spec['actions'][:2]):
            A[i+1]=np.array([off+6*((j+u)%15)+(v*k+w)%6 for off in [0,90] for j in range(15) for k in range(6)])
    else:raise ValueError(s0)
    assert all(np.array_equal(u[v],v[u]) for u in A for v in B)
    assert all(a[u,np.arange(m)].all() and len(set(u))==m for u in A)
    pa,pb,shape=choice
    order=list(pa);vert=list(pb)
    seq=[(0,A[order.pop(0)]) if t=='a' else (1,B[vert.pop(0)]) for t in shape]
    assert shape==shape[::-1]
    for key in 'XZ':
        out=[]
        for b,u in seq[::1 if key=='X' else -1]:
            if key=='X':pairs=[(s['anc'][key][j],b*m+i) for i,j in enumerate(u)]
            else:pairs=[((1-b)*m+j,s['anc'][key][i]) for i,j in enumerate(u)]
            out.append([int(q) for pair in pairs for q in pair])
        s['gates'][key,0]=out;s['gates'][key,1]=[]
    for a,b in zip(s['gates']['X',0],s['gates']['Z',0]):
        assert len(set(a+b))==n*2
    s['simultaneous']=True
    return x,z,s
def run(v):
    name,mode,i,choice,key=v;d=SCAN/name;d.mkdir(parents=True,exist_ok=True)
    f=d/(mode+'_'+str(i)+'_'+key+'.json')
    if f.exists():return
    r=hook_distance(load_doc(name),mode,choice,key);put(f,r)
    print(name,mode,i,key,r['d'],round(r['seconds'],3),flush=True)
def jobs(names):
    for j in [2,0,1]:
        for n in names:
            for k in 'XZ':yield n,'lr',j,[j if k=='X' else 2,j if k=='Z' else 0],k
    for i,pa in enumerate(itertools.permutations(range(3))):
        for n in names:
            for k in 'XZ':yield n,'mix',i,(list(pa),[0,1],'ababa'),k
if __name__=='__main__':
    names=sys.argv[1:] or ['qc_300_8_15','clp_360_8_18','clp_360_6_20']
    for f in names:simultaneous(load_doc(f),([0,1,2],[0,1],'ababa'))
    with ThreadPoolExecutor(7) as pool:list(pool.map(run,jobs(names)))
