"""Check the accounting and every direct upper witness of the masked searches.

The search streams are exploratory. Fresh exact solves are mandatory for
the selected codes, not for rejections stored only as a solver distance.
"""
from codes import *
from release import products,codekey,census
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import fast
S=OUT/'search'
def supports(tag):
    claimed={};direct={};lookup=census()+list(map(codekey,products()))
    for path in (S/tag/'short.jsonl',S/tag/'late.jsonl'):
        if not path.exists():continue
        for u in map(json.loads,open(path)):
            assert 'error'not in u and u['i']not in direct and u['sector']in ('X','Z')
            direct[u['i']]=u
    for obj in map(json.loads,open(S/(tag+'-exact.jsonl'))):
        i=obj['index']
        assert i not in direct and i not in claimed and len(obj['ds'])in [1,2] and min(obj['ds'])>0
        claimed[i]=obj
    counts=Counter()
    for j,v in enumerate(map(json.loads,open(S/tag/'hits.jsonl'))):
        k,n=v['k'],v['n']
        limit=max([11]+[c for a,b,c in lookup if a<=n and b>=k])
        counts['count']+=1
        if j in direct:
            r=direct.pop(j)
            x,z,_=construct(v['spec'])
            c,s=(x,z)if r['sector']=='Z'else(z,x)
            a=r['w']
            assert len(a)==len(set(a)) and min(a)>=0 and max(a)<n
            assert not (c[:,a].sum(1)%2).any()
            e=np.zeros(n,np.uint8);e[a]=1
            assert fast.rank(np.vstack((s,e)))==fast.rank(s)+1
            assert len(a)<=r.get('cutoff',11)<=limit
            counts['late'if 'cutoff'in r else 'early']+=1
        else:
            r=claimed.pop(j)
            assert v==r['input'] and (n,k)==(r['n'],r['k']) and min(r['ds'])<=limit
            counts['solves']+=1
    assert not claimed and not direct
    print('screen',tag,dict(counts),flush=True)
    return [counts[u]for u in ('count','early','solves','late')]
def verify():
    tags=['mask1','coverL','ringB']
    with ProcessPoolExecutor(3)as jobs:
        values=list(jobs.map(supports,tags))
    assert values==[[7029,0,7029,0],[53471,45782,7689,0],[47164,30019,16863,282]],values
if __name__=='__main__':verify()
