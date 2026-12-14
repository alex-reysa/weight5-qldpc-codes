"""Lift a nonempty set of compatible projected transport classes.

Uses the same local C tables in all runs. The frame test is optional at
Fano size. Each individual hit is subsequently rejected by an explicit
logical, or held out for promotion through the dual-solver workflow.
"""
import flow_solve as fs,flow_map as fm,jump_flow as jf,flow_filter as gate
from flow_map import ff,fr,np,edges_for
from codes import OUT,read,put,solve
from concurrent.futures import ThreadPoolExecutor
from cubic_upper import support
from collections import Counter
import json,time,sys
DIR=fs.DIR
def batch(n,L,g,F,ids,jump):
    H=L//3;A,idx=fr.allowed(L,g)
    m=jf if jump else fm
    u,c,y=(jf if jump else ff).options(F,ids)
    live=np.arange(len(ids));tables=[]
    for a in edges_for(n):
        cur=m.canonical(F,u,c,y,a)
        row=fm.table(L,A,idx,cur)
        keep=row.any(axis=(1,2,3))
        if not keep.any():return 0,[],[0]*(n+2)
        if not keep.all():
            live=live[keep];u=u[keep];c=c[keep];y=y[keep]
            row=row[keep];tables=[b[keep]for b in tables]
        tables.append(row)
    try:
        hit,vis=fs.complete(n,H,ids[live],tables)
    except OverflowError:
        if len(live)==1:raise
        a,b=np.array_split(ids[live],2)
        k,x,t=batch(n,L,g,F,a,jump);h,y,v=batch(n,L,g,F,b,jump)
        return k+h,x+y,(np.array(t)+v).tolist()
    return len(live),hit,vis
def path(n,L,g,j):return DIR/f'full_{n}_{L}_{g}_{int(j)}.json'
def series(n,L,g,jump,save=False,group=1200,ungated=False):
    assert (L,g)in [(21,20),(18,17)]or ((L,g)==(21,18)and not jump)
    t=time.monotonic()
    allq=list(gate.family(n,jump))
    if ungated:jobs=allq
    else:jobs=gate.prefilter(n,L,g,jump)
    count=0;live=0;total=0;hit=[];matches=[]
    print('profile',n,L,g,jump,len(jobs),sum(q[2]for q in jobs),flush=True)
    for r,(j,F,num)in enumerate(jobs):
        got=[];left=0
        for a in range(0,num,group):
            w,b,v=batch(n,L,g,F,np.arange(a,min(num,a+group)),jump)
            left+=w;got.extend(b)
        live+=left;total+=num;count+=len(got)
        if left:matches.append([j,num,left,len(got)])
        if got:hit.append(dict(j=j,count=num,F=F.tolist(),live=left,hits=got))
        if got or r%100==99:
            print('family',j,r+1,total,live,count,round(time.monotonic()-t,2),flush=True)
    ans=dict(n=n,L=L,g=g,jump=int(jump),frames=len(allq),trial=sum(z[2]for z in allq),
             screened=len(jobs),attempt=total,filtered=live,passed=count,reduced=matches,records=hit)
    fname=path(n,L,g,jump)
    if ungated:
        x=read(fname)
        assert all(x[k]==v for k,v in ans.items()if k not in ('screened','attempt'))
    elif save:put(fname,ans)
    else:assert read(fname)==ans
    print('PASS fields',n,L,g,jump,len(allq),ans['trial'],total,live,count,round(time.monotonic()-t,2),flush=True)
    return ans
def matrices(par):
    s,L,J,F,w=par
    return (jf if J else fm).construct(s,L,np.array(F),w[0],w[1:])
def trial(job):
    j,p,goal=job
    x,z=matrices(p);words=[]
    for k in 'XZ':
        w=sorted(solve(x,z,k)['witness']);words.append(w)
        if len(w)<goal:break
    return [j,p[-1],words]
def witnesses(s,L,g,jump,save=False,workers=3):
    f=path(s,L,g,jump);r=read(f)
    dst=f.with_suffix('.jsonl')
    jobs=[(v['j'],(s,L,jump,v['F'],w),g)for v in r['records']for w in v['hits']]
    if save:
        done=sum(1 for row in dst.open())if dst.exists()else 0
        with dst.open('a')as of,ThreadPoolExecutor(workers)as pool:
            for c,(j,w,proof)in enumerate(pool.map(trial,jobs[done:]),done+1):
                print(json.dumps([j,w,proof]),file=of,flush=True)
                if min(map(len,proof))>=g:print('CANDIDATE',s,L,g,jump,j,w,list(map(len,proof)),flush=True)
                if c%100==0:print('solved',c,len(jobs),flush=True)
    h=Counter()
    for (j,p,_),(r,w,words)in zip(jobs,map(json.loads,dst.open()),strict=True):
        assert j==r and p[-1]==w and len(words)in (1,2)
        x,z=matrices(p)
        for a,(C,S)in zip(words,[(z,x),(x,z)]):support(C,S,a)
        v=min(map(len,words))
        assert v<g or len(words)==2
        h[v]+=1
    print('transport witnesses',s,L,g,jump,len(jobs),dict(h),flush=True)
    return h
def tasks():
    for s in (7,10):
        for L,g in [(18,17),(21,20),(21,18)]:
            if s==10 and g<20:continue
            for j in range(1 if g==18 else 2):yield s,L,g,j
def replay():
    fr.verify()
    for s in (7,10):
        for j in (0,1):gate.check(s,j)
    jf.check(7,18);jf.check(7,21)
    for t in tasks():
        series(*t);witnesses(*t)
if __name__=='__main__':
    if 'audit'in sys.argv:replay()
    for v in sys.argv[1:]:
        if '_'not in v:continue
        t=tuple(map(int,v.strip(':+').split('_')))
        if not v.startswith(':'):series(*t,save=True,ungated=v.startswith('+'))
        if not v.startswith('+'):witnesses(*t,save=True)
