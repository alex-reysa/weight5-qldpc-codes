"""Probe the rank-two three-row support with doubled leaf incidences."""
from codes import *
import cloud,watch
from collections import Counter
D=OUT/'search/leaf2'
tag='leaf2'
def launch():
    D.mkdir(exist_ok=True)
    cmd='gcc -O3 -march=native -pthread /tmp/leaf_pair.c -o /tmp/leaf_pair; /tmp/leaf_pair "$XIPER_SHARD_INDEX" > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"; wc -l "$XIPER_RUN_OUT/"*.txt'
    cloud.start(tag,['src/v2/leaf_pair.c'],cmd,16,16,65,reduce=cloud.zipped(['budget.txt','hits.txt']),memory=2)
    watch.fetch(tag)
def spec(L,a,b,c,d):
    return dict(family='cycle',a=3,b=3,L=L,edges=[[0,j,0]for j in range(3)]+[[1,0,0],[1,0,a],[1,2,c],[2,1,0],[2,1,b],[2,2,d]])
def parse():
    root=ROOT/'results/xiper_downloads'/tag/'out'
    got=set();budget=Counter();nleft=Counter();expect=Counter()
    for L in range(17,71):
        for a in range(1,L//2+1):
            for b in range(a,L//2+1):expect[(a*43+b*17+L*31)%64,L]+=L*L
    for v in open(root/'budget.txt'):
        s,L,g,n,a,b,c,t=map(int,v.split());assert(s,L)not in got;got.add((s,L))
        assert n==expect[s,L] and n>=a>=b>=c>=t==min(240,c)
        budget.update(inputs=n,one=a,wind=b,arcs=c,retained=t);nleft[s,L]=t
    assert len(got)==54*64 and budget['inputs']==44286084
    tasks=[]
    for v in open(root/'hits.txt'):
        s,L,g,a,b,c,d=map(int,v.split());nleft[s,L]-=1
        assert 1<=a<=b<=L//2 and 0<=c<L and 0<=d<L and (a*43+b*17+L*31)%64==s
        tasks.append((L,g,a,b,c,d))
    assert len(tasks)==len(set(tasks)) and not any(nleft.values())
    print(dict(budget),flush=True)
    return sorted(tasks)
if __name__=='__main__':
    if 'launch'in sys.argv:launch()
    else:print(Counter(q[0] for q in parse()))
