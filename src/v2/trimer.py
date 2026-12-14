"""On a three-by-three cycle product let all off-diagonal shifts agree.
At time t the marked edges are a derangement of three symbols. The two
possible orientations give one Boolean variable per layer. They produce a
regular check, irrespective of the sequence. Learn clauses in that sequence.
"""
from shear3_solve import *
from collections import Counter
TR=DIRECT=OUT/'search/trimer'
@lru_cache(128)
def data(L,b):
    assert 0<=b<L
    spec=dict(family='cycle',a=3,b=3,L=L,edges=[[i,j,0 if i==j else (-b)%L]for i in range(3)for j in range(3)])
    x,z,_=construct(spec)
    n=3*L;t=np.arange(L)
    S=np.zeros((n,n),np.int32)
    for j,sign in it.product(range(3),(-1,1)):
        S[(j+sign)%3*L+(t-b)%L,j*L+t]=sign*(t+1)
    assert np.all((S!=0)==(x[:,:n]>np.eye(n)))
    return x,z,S
def make(L,b,word):
    x,z,S=data(L,b)
    B=np.array([0]+[int(t)for t in word])
    M=((S>0)==B[np.abs(S)])&(S!=0)
    assert np.all(M.sum(0)==1) and np.all(M.sum(1)==1)
    X,Z=transform(x,z,M.astype(np.uint8))
    return X,Z,M
def cut(sat,L,aux,cnt,cap):
    diff=[]
    for t in range(1,L+1):
        a,b=cnt[t],cnt[-t]
        cap-=min(a,b)
        diff.extend([t if a>b else -t]*abs(a-b))
    if cap>=len(diff):return
    if cap<0 or 2*cap<len(diff):
        # Interchanging two labels conjugates each derangement to its inverse.
        sat.add_clause([]);return
    for shift in range(L):
        for sign in [1,-1]:
            lits=[int((abs(i)-1+shift)%L+1)*(1 if i>0 else -1)*sign for i in diff]
            if len(diff)<=9 or cap==len(diff)-1:
                for clause in it.combinations(lits,cap+1):sat.add_clause([-t for t in clause])
            else:
                obj=CardEnc.atmost(lits=lits,bound=cap,top_id=aux[0],encoding=EncType.seqcounter)
                aux[0]=obj.nv;sat.append_formula(obj.clauses)
def run(job):
    L,b,g,cap=job
    x,z,S=data(L,b);n=3*L
    sat=Solver(name='cadical195');sat.add_clause([1])
    a=[];st='cap';aux=[L]
    for step in range(cap):
        sat.conf_budget(15000);ok=sat.solve_limited()
        if not ok:st='unsat'if ok is False else 'budget';break
        v=set(sat.get_model());word=''.join(str(int(t+1 in v))for t in range(L))
        X,Z,M=make(L,b,word);sol=[]
        for key in ('ZX'if step%2==0 else 'XZ'):
            r=solve(X,Z,key)
            d=r['exact_distance'];sol.append(d)
            if d>=g:continue
            w=np.zeros(2*n,np.uint8);w[r['witness']]=1
            if key=='Z':
                h,u=w[:n],w[n:]^(M@w[:n]%2)
                c,stab=x,z;e=S
            else:
                h,u=w[n:],w[:n]^(M.T@w[n:]%2)
                c,stab=z,x;e=S.T
            H=np.flatnonzero(h).tolist();W=np.flatnonzero(u).tolist()
            support(c,stab,H+[n+t for t in W]if key=='Z'else W+[n+t for t in H])
            rhs=(2*len(H)+len(W)-g)//2
            cnt=Counter(e[np.ix_(W,H)].ravel().tolist())
            cut(sat,L,aux,cnt,rhs)
            a.append([word,key,d,H,W]);break
        else:
            st='candidate'
            print('HIT',L,b,word,sol,'steps',step,flush=True);break
    sat.delete()
    return dict(L=L,b=b,g=g,cuts=a,status=st,hit=word if st=='candidate'else None)
def sweep(targets,workers=3):
    TR.mkdir(exist_ok=True);t=time.monotonic()
    with ThreadPoolExecutor(workers) as po:
        for L,g in targets:
            dest=TR/f'scan{L}_{g}.jsonl'
            trials=sorted(range(2,(L+1)//2+1),key=lambda b:abs(8*b-3*L))
            ix=sum(1 for l in dest.open()) if dest.exists()else 0
            with open(dest,'a')as f:
                for row in po.map(run,[(L,b,g,80)for b in trials[ix:]]):
                    print(json.dumps(row,separators=(',',':')),file=f,flush=True)
            v=list(map(json.loads,dest.open()))
            print(L,g,Counter(r['status']for r in v),sum(len(r['cuts'])for r in v),round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    if sys.argv[1:]:t=[tuple(map(int,a.split(',')))for a in sys.argv[1:]]
    else:t=[(27,14),(30,15),(20,12),(23,13),(26,14),(29,15),(31,16),(35,17),(39,18),(43,19),(47,20),(49,21),(55,21),(59,22),(65,23),(69,24)]
    sweep(t)
