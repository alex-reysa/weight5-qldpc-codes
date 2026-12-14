"""Re-open samples rejected at the higher Q cut but competitive in (n,k,d)."""
from frontier import *
from filter_exact import exact
from collections import Counter
def collect(tag):
    d=OUT/'search'/tag;d.mkdir(exist_ok=True)
    pool=known()|{(r['n'],r['k'],r['d'])for r in map(read,(OUT/'codes').glob('*.json'))}
    count=Counter();seen=set()
    with (d/'hits.jsonl').open('w') as fp:
        for f in sorted((OUT/'search').glob('*-exact.jsonl')):
            if f.stem==tag+'-exact':continue
            for line in open(f):
                if not line.endswith('}\n'):continue
                r=json.loads(line)
                if len(r['ds'])!=1 or min(r['ds'])<12:continue
                n,k=r['n'],r['k'];u=min(r['ds'])
                if any(p<=n and q>=k and t>=u for p,q,t in pool):continue
                v=r['input'];sp=quartet(v) if 's' in v else v['spec']
                if v.get('bound',1000)<u and any(p<=n and q>=k and t>=v['bound'] for p,q,t in pool):continue
                key=json.dumps(sp,sort_keys=True)
                if key in seen:continue
                seen.add(key);count[f.stem,n,k,u]+=1
                row=dict(n=n,k=k,spec=sp,origin=[f.stem,r.get('index')],bound=min(u,v.get('bound',1000)),label='recover')
                print(json.dumps(row),file=fp)
    print(sum(count.values()),count.most_common(35),flush=True)
if __name__=='__main__':
    tag=sys.argv[1];collect(tag)
    if len(sys.argv)>2:exact(tag,int(sys.argv[2]))
