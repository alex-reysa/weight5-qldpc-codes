"""Unpack gauge trials and check shard counts, job seeds and bounds."""
from run_gauge import *
import sys
def audit(tag):
    path=Path('results/xiper_downloads')/tag/'out';tasks=json.loads((OUT/tag/'tasks.json').read_text())
    rows=Counter();passes=Counter();tot=Counter();keep=0;uniq=set();by=Counter()
    for line in open(path/'budget.txt'):
        job,t,count,n,*bins=line.split();job=int(job);task=tasks[job]
        assert int(count)==task['draws'] and int(n)>=0
        rows[job,int(t)]+=1;tot[task['label'].split('_')[0]]+=int(count)
        for b in bins:
            d,m=map(int,b.split(':'));assert task['goal']<=d<=task['L']
            passes[task['label'].split('_')[0]]+=m;keep+=min(m,task['cap'])
    assert rows==Counter((j,i) for j in range(len(tasks)) for i in range(4))
    ls=[]
    for line in open(path/'hits.txt'):
        f=list(map(int,line.split()));r=materialize(tasks,f);v=tasks[f[0]];assert r['bound']>=r['goal']
        sig=json.dumps(r['spec'])
        if sig not in uniq:ls.append(r);uniq.add(sig)
        by[v['label'].split('_')[0]]+=1
    assert keep==sum(by.values())
    print(tag,len(tasks),tot,passes,by,keep,len(uniq))
    with open(OUT/tag/'hits.jsonl','w') as out:
        for r in sorted(ls,key=lambda r:(r['origin'])):print(json.dumps(r),file=out)
if __name__=='__main__':audit(sys.argv[1])
