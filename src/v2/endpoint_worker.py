"""One independent family of SAT instances per point, all input clocks allowed."""
from endpoint_cuts import screen
import os,sys,time,zlib,json,base64
from multiprocessing import get_context
import pysat
from pathlib import Path
def work(job):
    i,x,L,g,v=job
    a,m,c,dt=screen([10,L,g,[(z*x)%L for z in v],L,'cadical195',22000])
    return [i,x,L,g,a,c,dt,m]
if __name__=='__main__':
    q,lb=json.loads(zlib.decompress(base64.b64decode(os.environ['XIPER_POINT'])))
    print(q,len(lb),pysat.__version__)
    jobs=[[j,s,L,g,V]for j,L,V in lb for g in ([20]if L==20 else [21,20])for s in [1,-1]]
    with get_context('fork').Pool(4)as pool,open(Path(os.environ['XIPER_RUN_OUT'])/'trials.jsonl','w')as f:
        for j,item in enumerate(pool.imap_unordered(work,jobs)):
            print(json.dumps(item,separators=(',',':')),file=f,flush=True)
            if j%20==19:print('done',j+1,flush=True)
