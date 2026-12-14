"""Complete the signed transport systems by enumerating the remaining voltage field.
Works from Xiper's bit tables. Rejected assignments are not a universal
upper bound on distance outside this screen.
"""
import flow_map as fm
from flow_map import ff,tb,fr,np,mats,base,edges_for,time,sys
from codes import read,put,solve
from cubic_upper import support
from itertools import product
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
DIR=tb.DIR

def restrict(H,A,m,idx):
    # Backpropagated local projections at each step. Repeated doubling
    # computes the closure under the next residue translation.
    live=[];last=idx;B=A
    for j in range(idx,-1,-1):
        if j<idx:
            z=m[:,j]
            if not z.any():continue
            prev=B
            d=1
            while d<H:
                B=B|np.roll(B,tuple(d*z),(1,2,3));d*=2
            if np.array_equal(B,prev):continue
            if B.all():break
        live.append((j,B,m[:,:j]))
    return live

def complete(n,H,ids,tables,cap=1800000):
    iv,h,last=mats(n)
    phases=np.arange(len(ids),dtype=np.int32)[:,None]
    visits=[0]*(n+2)
    probes=[[]for _ in visits]
    for i,A in enumerate(tables):
        if A is None:continue
        for j,B,m in restrict(H,A,h[i],last[i]):
            if not B.any():return [],visits
            probes[j].append((B.mean(),B,m))
    for j,row in enumerate(probes):
        visits[j]=len(phases)
        for _,B,m in sorted(row,key=lambda v:v[0]):
            phases=phases[B[(phases[:,0],)+tuple(m@phases[:,1:].T%H)]]
            if not len(phases):return [],visits
        if j==n+1:break
        if len(phases)*H>cap:raise OverflowError(visits)
        phases=np.column_stack((np.repeat(phases,H,axis=0),np.tile(np.arange(H,dtype=np.int32),len(phases))))
    phases[:,1:]=phases[:,1:]@iv.T%H
    phases[:,0]=ids[phases[:,0]]
    return phases.tolist(),visits

def batch(n,L,g,F,ids):
    H=L//3;A,idx=fr.allowed(L,g)
    u,c,y=ff.options(F,ids)
    live=np.arange(len(ids));tables=[]
    for a in edges_for(n):
        cur=fm.canonical(F,u,c,y,a)
        row=fm.table(L,A,idx,cur)
        keep=row.any(axis=(1,2,3))
        if not keep.any():return 0,[],[0]*(n+2)
        if not keep.all():
            live=live[keep];u=u[keep];c=c[keep];y=y[keep]
            row=row[keep];tables=[b[keep] for b in tables]
        tables.append(row)
    hit,vis=complete(n,H,ids[live],tables)
    return len(live),hit,vis

def parameters(s):
    for j,(F,total)in enumerate(ff.records(s)):
        sat,zero,*_=ff.frame(F)
        yield j,F,(1<<len(sat))*3**len(zero)

def series(n,L,g,save=False,group=840,subset=None):
    t=time.monotonic();res=[];alltrial=0;filtered=0;calls=0;passed=0
    for j,F,num in parameters(n):
        if subset is not None and j not in subset:continue
        visits=np.zeros(n+2,np.int64);hits=[];left=0
        for lo in range(0,num,group):
            aa,h,v=batch(n,L,g,F,np.arange(lo,min(num,lo+group)))
            visits+=v;hits+=h;left+=aa
        count=len(hits);passed+=count
        alltrial+=num;filtered+=left;calls+=1
        print('frame',j,num,left,count,passed,round(time.monotonic()-t,2),flush=True)
        res.append(dict(j=j,count=num,F=F.tolist(),live=left,hits=hits))
    obj=dict(s=n,L=L,g=g,total=alltrial,filtered=filtered,hits=passed,records=res)
    fname=DIR/f'{n}_{L}_{g}.json'
    if subset is None:
        if save:put(fname,obj)
        else:assert read(fname)==obj
    print('signed',n,L,g,calls,alltrial,filtered,passed,round(time.monotonic()-t,2),flush=True)
    return obj

def raw(s,L,j,w):
    F=ff.records(s)[j][0]
    return fm.construct(s,L,F,w[0],w[1:])
def checkhit(args):
    s,L,g,j,w=args
    X,Z=raw(s,L,j,w);words=[]
    for k in 'XZ':
        q=solve(X,Z,k)
        words.append(sorted(q['witness']))
        if len(words[-1])<g:break
    return j,w,words
def screen(s,L,g,save=False,workers=4,limit=None):
    d=read(DIR/f'{s}_{L}_{g}.json')
    dst=DIR/f'{s}_{L}_{g}.jsonl'
    tasks=[(s,L,g,row['j'],w)for row in d['records']for w in row['hits']][:limit]
    if save:
        done=sum(1 for a in open(dst))if dst.exists()else 0
        with ThreadPoolExecutor(workers)as po,open(dst,'a')as f:
            for t,(j,w,h) in enumerate(po.map(checkhit,tasks[done:]),done+1):
                print(json.dumps([j,w,h]),file=f,flush=True)
                if min(map(len,h))>=g:print('QUALIFIES',s,L,g,j,w,list(map(len,h)),flush=True)
                if t%100==0:print('checked',s,L,g,t,len(tasks),flush=True)
    cnt=Counter()
    for (_,_,_,a,v),(j,w,h)in zip(tasks,map(json.loads,open(dst)),strict=True):
        assert (a,v)==(j,w)
        X,Z=raw(s,L,j,w)
        for z,(C,S)in zip(h,[(Z,X),(X,Z)]):support(C,S,z)
        cnt[min(map(len,h))]+=1
    print('signed candidates',s,L,g,len(tasks),cnt,flush=True)
if __name__=='__main__':
    for v in sys.argv[1:]:
        x=map(int,v.strip(':').split('_'))
        (screen if v.startswith(':')else series)(*x,save=True)
