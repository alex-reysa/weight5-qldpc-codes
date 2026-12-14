"""Synthesize simultaneous or separated clocks for two untagged patterns."""
from pulse_clock import *
def trial(q):
    a,b,i,j,t,f,limit=q
    r=design(a,b,t,f,limit)
    if r:
        print('hit',i,j,t,f,flush=True)
        put(DIR/N/f'free_{t}_{f}_{i}_{j}.json',r)
    return r
def clocks():
    x=[v for v in options('X')if ()not in v];z=[v for v in options('Z')if ()not in v]
    print('unflagged full',len(x),len(z),flush=True)
    with ThreadPoolExecutor(4) as po:
        for t,f,limit in [(7,10,3),(7,13,6),(7,16,6),(8,12,4),(8,16,4),(9,13,4),(10,12,3),(10,14,4),(12,14,4)]:
            tasks=[(a,b,i,j,t,f,limit)for i,a in enumerate(x)for j,b in enumerate(z)]
            hits=list(po.map(trial,tasks))
            print(t,f,sum(v is not None for v in hits),flush=True)
            if any(hits):break
if __name__=='__main__':clocks()
