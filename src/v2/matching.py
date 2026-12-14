"""Enumerate all choices of the omitted perfect matching on a cubic base."""
from hook_scan import *
from schedules import choose_cubic_matching
import random,collections
from concurrent.futures import as_completed
def matchings(doc,key):
    x,z,s=bare_lr(doc);m=len(x);L=doc['spec']['L'];r=m//L
    a=x[:,:m] if key=='X' else z[:,m:]
    A=a.reshape(r,L,r,L).any((1,3));assert (A.sum(0)==3).all()
    cols=[v.nonzero()[0].tolist() for v in A]
    def dfs(a):
        if len(a)==r:yield a;return
        for j in cols[len(a)]:
            if j not in a:yield from dfs(a+[j])
    return list(dfs([]))
def run_match(job):
    name,key,i,M=job;d=SCAN/name/'match';d.mkdir(parents=True,exist_ok=True)
    f=d/f'{key}_{i}.json'
    if f.exists():return read(f)
    doc=load_doc(name);x,z,s=bare_lr(doc)
    choose_cubic_matching(x,z,s,key,M)
    ce,se,h=bare.extension(s,z if key=='X' else x,x if key=='X' else z,key)
    a,b=(se,ce) if key=='X' else (ce,se)
    t=time.monotonic();res=solve(a,b,key,timeout=3600)
    ans=dict(name=name,mode='match',i=i,choice=M,key=key,d=res['exact_distance'],proof=res,seconds=time.monotonic()-t)
    put(f,ans);return ans
def scan(n,workers=5):
    doc=load_doc(n);jobs=[(n,k,i,a) for k in 'XZ' for i,a in enumerate(matchings(doc,k))]
    random.Random(1003).shuffle(jobs);hist=collections.Counter()
    with ThreadPoolExecutor(workers) as pool:
        for f in as_completed(pool.submit(run_match,j) for j in jobs):
            r=f.result();hist[r['key'],r['d']]+=1
            print(n,r['key'],r['i'],r['d'],round(r['seconds'],2),flush=True)
    print(hist)
if __name__=='__main__':scan(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 5)
