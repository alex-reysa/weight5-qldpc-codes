"""Score omitted cubic matchings with exact solves and transport of hook witnesses."""
from matching import *
from cubic_upper import support
from functools import lru_cache
N='mask_252_6_16'
@lru_cache(None)
def domain(name,k):
    doc=load_doc(name);L=doc['spec']['L'];x,z,s=bare_lr(doc);n=doc['n'];m=n//2
    H=x if k=='X' else z
    Ms=matchings(doc,k)
    inds=np.array(Ms)
    table={}
    for i,row in enumerate(H):
        a,b=[list(np.flatnonzero(row[t:t+m])+t) for t in (0,m)]
        if k=='Z':a,b=b,a
        assert len(a)==3 and len(b)==2
        table[tuple(b)]=np.ones(len(Ms),bool)
        for u in a:
            v=tuple(j for j in a if j!=u)
            table[v]=table.get(v,False)|(inds[:,i//L]==u%m//L)
    return doc,Ms,table
def certificate(name,k,r):
    doc,Ms,table=domain(name,k);n=doc['n']
    if r['mode']=='match':
        x,z,s=bare_lr(doc)
        assert Ms[r['i']]==r['choice']
        choose_cubic_matching(x,z,s,k,r['choice'])
    else:x,z,s=bare_lr(doc,r['choice'])
    ce,se,H=bare.extension(s,z if k=='X'else x,x if k=='X'else z,k)
    w=r['proof']['witness'];support(ce,se,w)
    assert len(w)==r['d']
    pairs=[tuple(np.flatnonzero(H[j-n]))for j in w if j>=n]
    return len(w)+sum((~table[p]).astype(int)for p in pairs)
def task(job):
    name,k,limit,save=job;doc,Ms,table=domain(name,k)
    p=SCAN/name;caps=np.full(len(Ms),doc['d'])
    seen=set();best=0;winner=None
    def accept(r):
        nonlocal best,winner
        costs=certificate(name,k,r)
        np.minimum(caps,costs,out=caps)
        if r['mode']=='match':
            assert caps[r['i']]==r['d']
            seen.add(r['i'])
            if r['d']>best or (r['d']==best and r['i']<winner):best,winner=r['d'],r['i']
    for f in sorted(p.glob(f'lr_*_{k}.json'))+sorted((p/'match').glob(k+'_*.json')):accept(read(f))
    rng=random.Random(241)
    for t in range(limit):
        if caps.max()<=best:break
        choices=np.flatnonzero(caps==caps.max()).tolist()
        j=rng.choice(choices)
        r=run_match((name,k,j,Ms[j]));accept(r)
        print(k,j,len(seen),r['d'],best,collections.Counter(caps.tolist()),flush=True)
    out=dict(count=len(Ms),tested=len(seen),winner=winner,value=best,upper=caps.tolist())
    fp=p/f'cubic_{k}.json'
    if save:put(fp,out)
    else:assert read(fp)==out
    print(k,len(seen),winner,best,'bound',max(caps),flush=True)
def analyze(name=N,limit=0,save=False):
    with ThreadPoolExecutor(2)as pool:list(pool.map(task,[(name,k,limit,save)for k in 'XZ']))
if __name__=='__main__':analyze(N,int(sys.argv[1]) if len(sys.argv)>1 else 0,'save'in sys.argv)
