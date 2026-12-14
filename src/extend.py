"""Extend an already certified tile, rerunning the full proofs on the result."""
import time,json,sys
from concurrent.futures import ThreadPoolExecutor
from tiles import *
from exact import exclude,tests
from pathlib import Path

def sweep(l,d):
    start=time.monotonic();root=Path('results/runs')
    spec=json.load(open(root/f'clean{l}.spec'))
    x,z,pos=build(spec);k=18
    labels=list(range(2*l*l))
    for a,q in spec['cuts']:labels.remove(q)
    seen=set();attempts=0
    with ThreadPoolExecutor(6) as pool:
        while True:
            jobs=[]
            for a,H in [('X',x),('Z',z)]:
                for j in np.flatnonzero((H.sum(0)==1)|(H.sum(0)==2)):
                    q=labels[j]
                    if (a,q) in seen:continue
                    if shorten(x,z,pos,j,a,4,4,8) is None:continue
                    _,i,b=pos[j]
                    jobs.append((min(i,l-1-i)+min(b,l-1-b),a,q,j))
            jobs.sort()
            def check(job):
                _,a,q,j=job
                u,v=shorten(x,z,pos,j,a,4,4,8)
                if len(pos)-1-fast.rank(u)-fast.rank(v)!=k:return False,0
                C=x if a=='X' else z
                check,stab=(u,v) if a=='X' else (v,u)
                rows=C[np.flatnonzero(C[:,j])]
                pivot=rows[rows.sum(1).argmin()]
                roots=np.flatnonzero(np.delete(pivot,j))
                ub=fast.isd(check,stab,trials=250,goal=d-1,deep=False,seed=2917+q)[0]
                if ub<d:return False,0
                bad,cnt=exclude(check,stab,d-1,roots)
                return not bad,cnt
            changed=False
            for i in range(0,len(jobs),6):
                batch=jobs[i:i+6];out=list(pool.map(check,batch));attempts+=len(out)
                for job,(ok,cnt) in zip(batch,out):
                    _,a,q,j=job
                    if not ok:seen.add((a,q))
                    elif not changed:
                        x,z=shorten(x,z,pos,j,a,4,4,8)
                        pos=np.delete(pos,j,axis=0);labels.pop(j)
                        spec['cuts'].append([a,q]);changed=True
                        (root/f'extended{l}.spec').write_text(json.dumps(spec))
                        print(l,len(pos),a,q,cnt,attempts,time.monotonic()-start,flush=True)
                if changed:break
            if not changed:break
    print('FINAL',l,len(pos),attempts,time.monotonic()-start,flush=True)
if __name__=='__main__':
    sweep(16,19)
