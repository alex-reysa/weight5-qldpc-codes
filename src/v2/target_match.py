"""Prioritize uncovered projected perfect matchings, testing high indices first."""
from hook_cover import *
from concurrent.futures import ThreadPoolExecutor

def job(v):
    name,k=v;doc=load_doc(name);M=matchings(doc,k)
    while True:
        if any(read(u)['d']==doc['d']for u in (SCAN/name/'match').glob(k+'_*.json')):break
        u=transfer(name,k);j=max((j for j,d in enumerate(u)if d>=doc['d']),default=-1)
        if j<0:break
        out=run_match((name,k,j,M[j]))
        print('solve',name,k,j,out['d'],out['seconds'],flush=True)
    transfer(name,k,True)
if __name__=='__main__':
    with ThreadPoolExecutor(2)as pool:list(pool.map(job,[(n,k)for n in sys.argv[1:]for k in 'ZX']))
