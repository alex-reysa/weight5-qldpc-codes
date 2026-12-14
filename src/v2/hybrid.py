"""Selective flags at the level of whole lifted check fibres.
Untagged hooks extend the CSS code. Each group of cancelling tags
can still be replaced by at most one data site per fault at weight 5.
"""
from matching import *
from cubic_upper import support
import collections
from collections import Counter
from circuits import bits
DIR=OUT/'circuit/selective'
PEAK='qc_396_6_22'
NEXT='qc_378_6_21'
@lru_cache(64)
def case(name,key):
    d=load_doc(name);x,z,s=bare_lr(d,(2,2))
    L=d['spec']['L'];n=d['n'];m=n//2
    assert m%L==0
    C,S=(z,x)if key=='X'else(x,z)
    a0=0 if key=='X'else m
    b0=m-a0
    sets=[]
    for t in S:
        pairs={}
        q=[int(j)+a0 for j in np.flatnonzero(t[a0:a0+m])]
        b=[int(j)+b0 for j in np.flatnonzero(t[b0:b0+m])]
        assert len(q)==3 and len(b)==2
        pairs[-1]=tuple(b)
        for j in q:pairs[(j-a0)//L]=tuple(i for i in q if i!=j)
        assert len(pairs)==4
        sets.append(pairs)
    assert len(set(t for pair in sets for t in pair.values()))==4*m
    return d,C,S,L,m,sets,matchings(d,key)

def build_ext(C,S,h):
    n=C.shape[1];assert h.shape[1]==n
    ce=np.column_stack((C,C@h.T%2))
    se=np.block([[S,np.zeros((len(S),len(h)),np.uint8)],
                 [h,np.eye(len(h),dtype=np.uint8)]])
    return ce,se
def extension(name,key,choice):
    d,C,S,L,m,sets,M=case(name,key)
    h=[];labels=[];dups=set()
    for i,q in enumerate(sets):
        u=i//L;v=choice[u]
        for t in ([]if v==-2 else [-1]if v==-1 else [-1,v]):
            h.append(q[t]);labels.append((u,t))
    assert len(h)==len(set(h))
    H=np.zeros((len(h),2*m),np.uint8)
    if len(h):H[np.arange(len(h))[:,None],np.array(h)]=1
    ce,se=build_ext(C,S,H)
    return ce,se,h,labels
def exercise(name,key,opt):
    d,C,S,L,m,sets,M=case(name,key)
    p=DIR/name/key;p.mkdir(exist_ok=True,parents=True)
    q=''.join('f' if v==-2 else 'b' if v==-1 else str(v) for v in opt)
    path=p/(q+'.json')
    if path.exists():return read(path)
    t=time.monotonic()
    ce,se,h,labels=extension(name,key,opt)
    rep=solve(*((se,ce)if key=='X'else (ce,se)),key,timeout=4000)
    n=d['n'];w=rep['witness'];support(ce,se,w)
    links=[h[i-n]for i in w if i>=n]
    sites=[i for i in w if i<n]
    need=sorted(set(labels[i-n]for i in w if i>=n))
    result=dict(name=name,key=key,choice=opt,proof=rep,d=len(w),support=sites,hooks=links,needed=need)
    put(path,result)
    print(name,key,q,len(w),len(links),need,round(time.monotonic()-t,2),flush=True)
    return result
def test(job):
    name,key=job
    d,C,S,L,m,sets,M=case(name,key)
    exercise(name,key,[-1]*(m//L))
if __name__=='__main__':
    with ThreadPoolExecutor(4)as p:list(p.map(test,[(n,k)for n in (PEAK,NEXT)for k in 'XZ']))
