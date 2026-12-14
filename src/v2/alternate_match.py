"""Interleave distinct omitted matchings on the even/odd components of A.
Test lifted-graph choices by the contact pairs in all existing witnesses."""
from hook_cover import *
import itertools as it
NAME='qc_396_6_22'
def costs(name,key):
    doc=load_doc(name);L=doc['spec']['L'];n=doc['n'];m=n//2
    assert L%2==0 and all(t%2==0 for i,j,t in doc['spec']['edges'])
    x,z,s=bare_lr(doc);h=x if key=='X'else z
    M=matchings(doc,key);r=len(M)
    A=(x[:,:m] if key=='X'else z[:,m:])
    U=np.array(M)
    by=collections.defaultdict(list)
    for i,row in enumerate(A):
        cols=list(np.flatnonzero(row))
        assert len(cols)==3
        for a,b in it.combinations(cols,2):
            t=next(j for j in cols if j not in (a,b))
            by[a,b].append((i//L,t//L))
    d=SCAN/name
    def library():
        seen=set()
        for file in sorted(d.glob(f'lr_*_{key}.json'))+sorted((d/'match').glob(key+'_*.json')):
            row=read(file)
            if row['d']>=doc['d']:continue
            if file.parent.name=='match':ce,se,t=schedule(name,key,row['choice'])
            else:
                x,z,s=bare_lr(doc,row['choice']);c,st=(z,x)if key=='X' else(x,z)
                ce,se,H=bare.extension(s,c,st,key);t=[tuple(w.nonzero()[0])for w in H]
            w=row['proof']['witness'];support(ce,se,w)
            pairs=[t[i-n]for i in w if i>=n]
            yield row['d'],pairs
        for file in sorted((d/'alternating').glob(key+'_*.json')):
            o=read(file);yield o['d'],o['pairs']
    costs=np.full((r,r),doc['d'],int)
    cnt=np.zeros((r,r),int)
    for length,pairs in library():
        missing=np.zeros((2,r),int)
        for a,b in pairs:
            if (a<m)==(key=='X'):
                choices=by[a%m,b%m]
                assert choices and a%2==b%2
                missing[a%2]+=np.all([U[:,i]!=j for i,j in choices],axis=0)
        p=length+missing[0,:,None]+missing[1,None,:]
        p=np.minimum(p,p.T)
        np.minimum(costs,p,out=costs)
        cnt+=(p<=doc['d']+1)
    print(name,key,Counter(np.triu(costs).ravel().tolist()),flush=True)
    return costs,cnt
def assembly(doc,key,M):
    x,z,s=bare_lr(doc);L=doc['spec']['L'];m=len(x)
    w=len(M[0]);q=len(M)
    assert q==2 and len(M[1])==w and m==w*L
    opts=[[q*u+e for u in M[e]] for e in range(q)]
    combined=[p for pair in zip(*opts)for p in pair]
    # Relabel within each fibre into even then odd coordinates.
    perm=np.arange(m).reshape(-1,L//q,q).transpose(0,2,1).ravel()
    cols=np.r_[perm,m+perm]
    T={k:[s['anc'][k][i] for i in perm]for k in 'XZ'}
    new=copy.deepcopy(s);new['anc']=T
    choose_cubic_matching(x[perm][:,cols],z[perm][:,cols],new,key,combined)
    j=int(key=='Z')
    s['gates'][key,j]=[[int(cols[p]) if p<2*m else p for p in layer]for layer in new['gates'][key,j]]
    return x,z,s
def test(name,key,i,j):
    doc=load_doc(name);L=doc['spec']['L'];n=doc['n'];M=matchings(doc,key)
    out=SCAN/name/'alternating';out.mkdir(exist_ok=True)
    file=out/f'{key}_{i}_{j}.json'
    if file.exists():return read(file)
    x,z,s=assembly(doc,key,[M[i],M[j]])
    ce,se,h=bare.extension(s,z if key=='X' else x,x if key=='X' else z,key)
    a,b=(se,ce)if key=='X'else(ce,se)
    start=time.monotonic();res=solve(a,b,key,timeout=5600)
    fields=[v.nonzero()[0].tolist() for v in h]
    pairs=[fields[t-n] for t in res['witness'] if t>=n]
    r=dict(key=key,i=i,j=j,choice=[M[i],M[j]],d=res['exact_distance'],pairs=pairs,proof=res,seconds=time.monotonic()-start)
    put(file,r);print(name,key,i,j,r['d'],r['seconds'],flush=True);return r
def greedy(key,limit=8):
    name=NAME;doc=load_doc(name)
    for h in range(limit):
        costs0,cnt=costs(name,key)
        options=[(int(cnt[i,j]),int(i),int(j))for i,j in np.argwhere(np.triu(costs0,1)==doc['d'])]
        if not options:break
        _,i,j=min(options)
        print('attempt',key,i,j,len(options),flush=True)
        if test(name,key,i,j)['d']>=doc['d']:return
if __name__=='__main__':
    if 'run'in sys.argv:
        with ThreadPoolExecutor(2) as pool:list(pool.map(greedy,'XZ'))
    else:
        for k in 'XZ':costs(NAME,k)
