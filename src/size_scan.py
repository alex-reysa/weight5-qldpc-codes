from tiles import *
import time,json
from multiprocessing import get_context
from exact import exclude

def assess(job):
    l,h=job
    spec=base('B4',l,h);x,z,pos=build(spec);n=len(pos)
    start=time.monotonic()
    ds=[]
    for H,S in ((z,x),(x,z)):
        d,v=fast.isd(H,S,trials=420,deep=False,seed=23)
        ds.append(int(d))
    return dict(lx=l,ly=h,n=n,k=n-fast.rank(x)-fast.rank(z),ub=ds,Q=18*min(ds)**2/n,seconds=time.monotonic()-start)

if __name__=='__main__':
    start=time.monotonic()
    jobs=[(l,h) for l in range(9,18) for h in range(9,18) if abs(l-h)<=3]
    with get_context('fork').Pool(9) as pool:
        for row in pool.imap_unordered(assess,jobs):
            print(json.dumps(row),flush=True)
    print('seconds',time.monotonic()-start)
