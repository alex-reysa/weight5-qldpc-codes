"""Reference enumeration of quartets using the antipodal test.
Only for the small top-distance sets; used independently of the C search.
"""
from antipode import *
import json,time,hashlib
from pathlib import Path
from functools import lru_cache
@lru_cache(None)
def mats(s):
    from contextlib import redirect_stdout
    import io
    with redirect_stdout(io.StringIO()):g,p,seq=choose(s)
    iv=np.rint(np.linalg.inv(seq)).astype(int);n=s+1
    assert np.array_equal(iv@seq,np.eye(n,dtype=int))
    h=g@iv;last=np.array([max(np.flatnonzero(w.any(0)))+1 for w in h])
    assert len(set(last))>1
    return iv,h,last
def rank_table(L,goal):
    D=table(L)
    a=np.argwhere(D>=goal)
    S=np.zeros((L,L,L),int)
    if len(a)==0:return S,a
    x,y,z=a.T
    v=np.zeros((4,4,len(a)),int)
    v[1,2]=x;v[1,3]=y;v[2,3]=z;v-=v.transpose(1,0,2)
    z0=x*L**2+y*L+z
    rep=z0.copy()
    for i,j,k,l in itertools.permutations(range(4)):
        p=np.array((v[i,j]+v[j,k]-v[i,k],v[i,j]+v[j,l]-v[i,l],v[i,k]+v[k,l]-v[i,l]))
        for pm in (-1,1):
            u=pm*p%L;assert np.array_equal(D[tuple(u)],D[tuple(a.T)])
            rep=np.minimum(rep,u[0]*L**2+u[1]*L+u[2])
    S[tuple(a.T)]=D[tuple(a.T)].astype(int)*L**3+rep
    return S,a[rep==z0]
def enumerate_tuples(s,L,goal):
    score,first=rank_table(L,goal)
    iv,h,last=mats(s)
    if not len(first):return []
    layers=sorted(set(last)-{3});free=forms(s)[0]
    out=[]
    def rec(a,n,threshold):
        if n==len(layers):
            out.extend((a@iv.T%L).tolist());return
        w=layers[n];extra=w-a.shape[1]
        block=(L**extra)
        forms0=h[last==w,:,:w].reshape(-1,w).T
        add=np.indices((L,)*extra).reshape(extra,-1).T
        limit=max(1,150000//block)
        for i in range(0,len(a),limit):
            sl=a[i:i+limit]
            b=np.column_stack([np.repeat(sl,block,axis=0),np.tile(add,(len(sl),1))])
            idx=(b@forms0%L).reshape(len(b),-1,3)
            valid=(score[tuple(idx.transpose(2,0,1))]>=threshold).all(1)
            if valid.any():rec(b[valid],n+1,threshold)
    for row in first:rec(row.reshape(1,-1),0,score[tuple(row)])
    return sorted(out)
def instance(s,L,v):
    e=[0]*(2*s)
    for t,x in zip(forms(s)[0],v):e[t]=x
    return dict(s=s,L=L,shifts=e)
def top(s):
    for L in range(12,420//(2*s)+1):
        k=6 if s==7 else 8
        goal=int(np.sqrt(7.2*L*2*s/k))+1
        if goal<=L:yield s,L,goal
def audit():
    records=[]
    for s,L,goal in [*top(10),*top(7)]:
        start=time.monotonic();out=enumerate_tuples(s,L,goal)
        print('ceiling',s,L,goal,len(out),round(time.monotonic()-start,4),out[:1],flush=True)
        records.extend(dict(**instance(s,L,v),goal=goal) for v in out)
    return records
if __name__=='__main__':
    out=audit()
    (Path('results/v2/search')/'ceiling.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in out))
