"""Field-valued voltage spaces for binary masks from cover5.c."""
from masks import *
from mask_structures import brank
from cloud import ROOT
def collect(tag):
    d=Path('results/v2/search')/tag;d.mkdir(exist_ok=True)
    src=ROOT/tag/'out';stats=Counter();groups=Counter();summ=defaultdict(Counter);seen=set()
    for line in open(src/'budget.txt'):
        n,r,s,i,b,v,w,h,k=map(int,line.split())
        assert (n,r,s,i) not in seen and 0<=k<=h<=w<=v<=b
        stats.update(valid=b,configured=v,joined=w,covers=h,saved=k);seen.add((n,r,s,i))
    assert len(seen)==len({z[:3] for z in seen})*64
    print(stats,flush=True)
    rng=random.Random(192958)
    with open(d/'templates.jsonl','w') as fp:
        for j,line in enumerate(open(src/'hits.txt')):
            n,r,s,i,sig,*v=map(int,line.split());x=v[:r];z=v[r:]
            assert len(z)==s and all(row.bit_count()==5 for row in v)
            assert all((a&b).bit_count()%2==0 for a in x for b in z)
            deg=[[sum(t>>u&1 for t in side) for u in range(n)] for side in [x,z]]
            assert min(map(min,deg))>=1 and max(map(sum,zip(*deg)))<=5
            excess=n-r-s;rare=min(map(min,deg))==1
            key=f'{n}_{excess}_{int(rare)}'
            stats['from_worker']+=1;summ[key]['binary']+=1
            # A same-sector pair of leaves at one check always supplies a weight-2
            # undetectable operator. The thinning heuristic does not test degeneracy.
            if any(sum(t>>u&1 for u in range(n) if b[u]==1)>=2 for side,b in zip([x,z],deg) for t in side):continue
            stats['no_leaf_pair']+=1
            k0=n-brank(x)-brank(z);count=0
            for p in pairings(x,z,rng,limit=18):
                m=equations(x,z,p);stats['consistent_pair_sets']+=1
                if not m:continue
                stats['connected_masks']+=1
                try:w=basis(m,101)
                except ValueError:continue
                if not w:continue
                stats['spaces']+=1;summ[key]['spaces']+=1
                groups[excess,rare,w['nv']]+=1
                record=dict(n=n,x=x,z=z,pairs=p,k0=k0,nv=w['nv'],key=key,i=j,sig=sig,excess=excess,rare=rare)
                print(json.dumps(record,separators=(',',':')),file=fp)
                count+=1
                if count>=3:break
            if count:stats['accepted_graphs']+=1
            if j%5000==4999:print(j+1,stats,flush=True)
    print(stats,groups.most_common(24),flush=True)
    (d/'summary.json').write_text(json.dumps(dict(totals=stats,classes=summ),indent=1))
if __name__=='__main__':collect(sys.argv[1])
