"""Learn short logical constraints from small QEDist calls on matching perturbations."""
from pair3_sat import *
import os
def transform(x,z,M):
    n=len(x);X=x.copy();Z=z.copy()
    X[:,:n]^=x[:,n:]@M%2
    Z[:,n:]^=z[:,:n]@M.T%2
    assert (X.sum(1)==5).all()and (Z.sum(1)==5).all()
    return X,Z
def probe(job):
    L,v,g,T,cap=job
    item=early(L,v,g,T)
    if not item:return dict(v=v,status='filter')
    s,I,J=item
    M=uvolts(v)
    x,z,_=construct(complete3.spec3(L,v))
    n=3*L;e=np.zeros((n,n),dtype=int)
    t=np.arange(L)
    for i,j in it.product(range(3),repeat=2):
        e[i*L+(t+M[i,j])%L,j*L+t]=I[i,j]
    cuts=[];st='cap'
    for step in range(cap):
        s.conf_budget(6000);ok=s.solve_limited()
        if not ok:st='unsat'if ok is False else 'budget';break
        chosen=[q for q in s.get_model()if 0<q<=9*T]
        mask=np.zeros(9*T+1,np.uint8);mask[chosen]=1;A=mask[e]
        assert (A.sum(1)==1).all()and(A.sum(0)==1).all()
        X,Z=transform(x,z,A)
        for key in ('XZ'if step%2==0 else 'ZX'):
            cert=solve(X,Z,key)
            d=cert['exact_distance']
            if d>=g:continue
            w=np.zeros(2*n,np.uint8);w[cert['witness']]=1
            if key=='Z':
                h,u=w[:n],w[n:]^(A@w[:n]%2)
                c,stab=x,z
            else:
                h,u=w[n:],w[:n]^(A.T@w[n:]%2)
                c,stab=z,x
            H=np.flatnonzero(h).tolist();W=np.flatnonzero(u).tolist()
            support(c,stab,H+[n+t for t in W] if key=='Z'else W+[n+t for t in H])
            rhs=(2*len(H)+len(W)-g)//2
            if key=='Z':layer(s,I,M,H,W,rhs,L,T)
            else:layer(s,J,(-M.T)%L,H,W,rhs,L,T)
            cuts.append((key,d,H,W))
            break
        else:
            st='candidate';QA=graph(X,Z)
            assert QA['k']==4
            print('HIT',L,g,T,v,chosen,flush=True)
            s.delete();return dict(v=v,cuts=cuts,status=st,chosen=chosen)
    s.delete()
    return dict(v=v,cuts=cuts,status=st)
def run(L,g,T=None,cap=35,workers=4,job='near'):
    if not T:T=L
    pool=read(BASE/f'{job}{L}_{g}.json')
    todo=[(L,v,g,T,cap)for v in pool]
    dest=BASE/f'learn{L}_{g}_{T}_{job}.jsonl';hist=Counter()
    ix=sum(1 for l in open(dest))if dest.exists() else 0
    now=time.monotonic()
    with open(dest,'a')as out,ThreadPoolExecutor(workers)as po:
        for j,line in enumerate(po.map(probe,todo[ix:])):
            hist[line['status']]+=1
            print(json.dumps(line,separators=(',',':')),file=out,flush=True)
            if j%25==24 or j+ix+1==len(todo):
                print('L',L,g,'done',j+1+ix,'/',len(todo),hist,round(time.monotonic()-now,2),flush=True)
if __name__=='__main__':
    for item in sys.argv[1:]:run(*map(int,item.split(',')))
