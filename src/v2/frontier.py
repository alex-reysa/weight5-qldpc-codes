"""Finite, archive-relative (n,k,d) dominance. Reported d is used as listed."""
from codes import *
import csv,collections
def census():
    with (ROOT/'results/public_census.csv').open() as fp:
        return [(int(r['n']),int(r['k']),int(r['d'])) for r in csv.DictReader(fp) if int(r['max_check'])<=5]
def frontier(v):
    return sorted(t for t in set(v) if not any(n<=t[0] and k>=t[1] and d>=t[2] and (n,k,d)!=t for n,k,d in v))
def known():
    return set(census()) | {(320,8,16),(360,8,18),(360,6,20)}
def prev(sectors=False):
    ret={}
    for f in (OUT/'search').glob('*-exact.jsonl'):
        for line in open(f):
            if not line.endswith('}\n'):continue
            r=json.loads(line);v=r['input']
            if len(r['ds'])!=2 or min(r['ds'])<12:continue
            key=r['n'],r['k'],min(r['ds']);origin=f.stem
            rec=ret.setdefault(key,dict(file=origin,record=r,count=0));rec['count']+=1
            if max(r['ds'])<max(rec['record']['ds']):rec.update(file=origin,record=r)
    return ret
if __name__=='__main__':
    records=prev();pool=known()
    for t in frontier(set(records)|pool):
        if t in pool:continue
        n,k,d=t;r=records[t]
        print(t,round(k*d*d/n,4),r['file'],r['record']['ds'],r['record']['input'].get('label'),r['count'])
    for tag in sys.argv[1:]:
        best=collections.defaultdict(tuple);ns=collections.Counter()
        for line in open(OUT/'search'/(tag+'-exact.jsonl')):
            r=json.loads(line);g=r['input']['label'].split('_')[0]
            ns[g]+=1
            best[g]=max(best[g],(round(r['Qcap'],5),r['n'],r['k'],min(r['ds'])))
        print(ns,dict(best))
