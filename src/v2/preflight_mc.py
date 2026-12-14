"""Offline integrity audit of every completed fixed panel, ahead of aggregation."""
from stats import *
import expanded as e,marks_mc as a,pulse_mc as pm
import hybrid_mc as hc
from secure import valid

def check(tags=None,regen=None):
    samples={};bins=defaultdict(list);seeds=set()
    choices={t:(design_rows,None)for t in TAGS}
    choices.update({t:(e.rows,e.ENGINE) for t in e.BATCHES})
    choices.update({h.TAG:(h.rows,h.ENGINE)for h in (a,pm,hc)})
    for t,(fn,bundle) in choices.items():
        if tags and t not in tags:continue
        if not valid(t) or (any(v.get('result')!='passed' for v in read(XDIR/t/'out/index.json')['entries'])
                            and not (OUT/'recovery'/t/'merged/outcomes.jsonl').is_file()):
            print('pending',t,flush=True)
            continue
        check_tag(t,seeds,samples,bins,design_fn=fn,bundle=bundle)
    data=summary(bins)
    print('verified total',len(data),'cells,',sum(x['shots']for x in data),'trials,',sum(x['failures']==0 for x in data),'zeros',flush=True)
    if regen is not None:
        batches=defaultdict(list)
        for (name,kind,b,m,p,d),h in samples.items():
            if not regen or name in regen:batches[name,kind,b].append((m,p,d,h))
        with ProcessPoolExecutor(4)as pool:
            n=sum(pool.map(ctemplate,batches.items()))
        assert n==sum(map(len,batches.values()))
        print('PASS local Stim recomputation for',n,'completed comparisons',flush=True)
if __name__=='__main__':
    check(regen=['prior192','prior420'] if 'reverse'in sys.argv else []if 'regen'in sys.argv else None)
