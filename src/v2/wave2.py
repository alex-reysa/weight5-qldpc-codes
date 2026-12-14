"""Random variable-circumference sweeps, including even and tessellated vertical cycles."""
from cloud import *
if __name__=='__main__':
    items=[(7,15,3,14),(7,16,4,15),(7,18,3,16),(7,20,4,17),(7,21,3,18),(7,14,2,13),
           (10,20,2,20),(10,20,4,20),(10,20,5,20),(10,21,3,21),(10,21,7,21),(10,18,3,18),
           (10,19,1,18),(10,17,1,17),(10,13,1,13),(10,12,1,12)]
    d=Path('results/v2/search/q2.points')
    d.write_text(''.join(f'{a} {b} {c} {t} 30000000 {1370191+19*i} 160\n' for i,(a,b,c,t) in enumerate(items)))
    start('q2',['src/v2/quartet.c','src/v2/quartet.sh'],'sh /tmp/quartet.sh',d,reduce=zipped(['hits.jsonl','budget.txt']),memory=2)
