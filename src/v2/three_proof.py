"""Short logicals on the remaining three-orbit lifts. Only upper witnesses
are used for non-records. The separate certification path is required for
any new frontier contribution.
"""
from three_rank import *
from concurrent.futures import ThreadPoolExecutor
from cubic_upper import support
from concurrent.futures import as_completed
import hashlib
def solve_r(q):
    t,L,w,k,g,rank=q
    X,Z,_=construct(example(t,L,w))
    # One short upper witness is enough. A few asymmetric k=2 cases
    # have a very long complementary distance. Probe the dependent
    # sector first, retaining a null if the X solve was unnecessary.
    cert=[None,None]
    for key in ('ZX' if k==2 and not rank[0] else 'XZ'):
        sol=solve(X,Z,key,timeout=600)
        assert sol['k']==k
        cert['XZ'.index(key)]=sorted(sol['witness'])
        if len(sol['witness'])<g:break
    return cert[:1] if cert[1]is None else cert
def order(rows):
    return sorted(rows,key=lambda v:(-v[3],hashlib.sha256(json.dumps(v).encode()).hexdigest()))
def run(save=False,workers=4,limit=None,verify=False):
    pool=order(batch(check=verify))[:limit]
    t=time.monotonic()
    dest=D/'short.jsonl'
    if save:
        done=0
        if dest.exists():
            for a,line in zip(pool,dest.open()):
                b,w=json.loads(line);assert a==b
                done+=1
        counts=Counter()
        with ThreadPoolExecutor(workers)as po,dest.open('a')as f:
            for j,w in enumerate(po.map(solve_r,pool[done:]),done):
                r=pool[j];print(json.dumps([r,w],separators=(',',':')),file=f,flush=True)
                distance=min(len(s)for s in w if s);counts[distance]+=1
                if distance>=r[-2]:print('QUALIFIES',r,w,flush=True)
                if j%500==499 or j%100==99 and j<500:print('tested',j+1,len(pool),dict(counts),round(time.monotonic()-t,2),flush=True)
    if not verify and save:return
    stats=Counter()
    for j,(r,saved)in enumerate(zip(pool,map(json.loads,dest.open()),strict=True)):
        assert r==saved[0]
        t0,L,w,k,g,R=r
        X,Z,_=construct(example(t0,L,w))
        a=saved[1]
        assert len(a)in (1,2)
        for v,(C,S)in zip(a,[(Z,X),(X,Z)]):
            if v is not None:support(C,S,v)
        d=min(len(s)for s in a if s)
        assert d<g,(r,d)
        stats[k,d]+=1
    print('PASS three orbit',sorted(stats.items()),flush=True)
if __name__=='__main__':run('save'in sys.argv,int(sys.argv[1]),int(sys.argv[2])if sys.argv[2].isdigit()else None,'deep'in sys.argv)
