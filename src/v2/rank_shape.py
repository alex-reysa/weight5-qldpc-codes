"""Explore larger connected projections by completing a small basis of rows."""
from pathlib import Path
import cloud,watch,json,sys
from bases import info,kernel,supports
import numpy as np,networkx as nx
D=Path('results/v2/search')
def cases():
    for s,lo in [(7,3),(8,3),(9,3),(10,4),(11,5),(12,5),(13,5),(14,5),(15,5),(16,6),(17,7)]:
        for r in range((s+1)//2,s-lo+1):
            twin=s<=11 or (s==12 and r==6) or (s==13 and r==7) or (s==14 and r==7)
            yield r,s,int(not twin)
def launch(tag):
    d=D/tag;d.mkdir(exist_ok=True)
    jobs=list(cases());bags=[[]for i in range(16)]
    for i,rec in enumerate(reversed(jobs)):bags[i%16].append(rec)
    assert all(bags)
    (d/'points').write_text(''.join(' '.join(str(j)for row in bag for j in row)+'\n' for bag in bags))
    setup=Path('src/v2/getbases.sh').read_text().split('for n in ')[0]
    setup=setup.replace('genbg geng','genbg shortg')
    cmd=setup+'''
gcc -O3 -march=native -pthread /tmp/rank_shape.c -o /tmp/filter
set -- $XIPER_POINT
while [ "$#" -gt 0 ];do
 opt=-cq
 if [ "$3" = 1 ];then opt=-czq;fi
 r="$1";s="$2";w="$3"
 bash -e -o pipefail -c "./genbg $opt -d3:1 -D3:3 $r $s | /tmp/filter $r $s $w 2>>$XIPER_RUN_OUT/budget.txt > /tmp/list.g6"
 touch "$XIPER_RUN_OUT/hits.txt"
 if [ -s /tmp/list.g6 ];then
    ./shortg -q /tmp/list.g6 /tmp/unique.g6
    sed "s/^/$r $s $w /" /tmp/unique.g6 >>"$XIPER_RUN_OUT/hits.txt"
 fi
 shift 3
done'''
    cloud.start(tag,['src/v2/rank_shape.c'],cmd,d/'points',minutes=75,reduce=cloud.zipped(['budget.txt','hits.txt']),memory=3)
    watch.fetch(tag)
def audit(tag='shape'):
    source=cloud.ROOT/tag/'out'
    book={};results={}
    for line in open(source/'budget.txt'):
        r,s,w,g,i,v,n=map(int,line.split())
        assert (r,s,w) not in book and v<=i<=g
        book[r,s,w]=[g,i,v,n,0]
    assert set(book)==set(cases())
    for line in open(source/'hits.txt'):
        a,b,t,raw=line.strip().split()
        r,s,w=map(int,(a,b,t))
        G=nx.from_graph6_bytes(raw.encode());assert nx.is_connected(G) and nx.is_bipartite(G)
        B,W=map(sorted,nx.bipartite.sets(G))
        m=nx.to_numpy_array(G,nodelist=B+W,dtype=np.uint8)[:s,s:]
        assert (m.sum(0)==3).all() and (m.sum(1)==3).all()
        k,d=info(m);assert k==2*(s-r) and (not w or min(d)>=4)
        rec=book[r,s,w];rec[-1]+=1
        results[f'H{s}_{k}_{rec[-1]}']=dict(k=k,minimum=d,shape=[s,s],edges=supports(m))
    print([(t,book[t])for t in sorted(book)])
    (D/tag/'shapes.json').write_text(json.dumps(results,indent=1))
    return results
if __name__=='__main__':
    if 'submit' in sys.argv:launch('shape')
    audit()
