from antipode import verify,table
from constraint import *
def anti(tag,items,limit=3000):
    d=Path('results/v2/search')/tag;d.mkdir(exist_ok=True)
    for s in [7,10]:verify(s)
    (d/'expand.h').write_text(generate(7)+generate(10))
    src=Path('src/v2/constraint.c').read_text().replace('static void table(void){','#include "anti.h"\nstatic void table(void){').replace('if(end!=m)abort();','if(end!=m)abort();antipodal();')
    (d/'anti.c').write_text(src)
    (d/'params.json').write_text(json.dumps(dict(items=items,limit=limit)))
    (d/'run.sh').write_text('''set -eu
gcc -O3 -march=native -pthread /tmp/anti.c -o /tmp/search
'''+''.join(f'/tmp/search {s} {L} {goal} "$XIPER_SHARD_INDEX" "$XIPER_SHARD_TOTAL" {limit} >> "$XIPER_RUN_OUT/hits.txt" 2>> "$XIPER_RUN_OUT/budget.txt"\n' for s,L,goal in items))
    start(tag,[d/'anti.c','src/v2/anti.h',d/'expand.h',d/'run.sh'],'sh /tmp/run.sh',minutes=45,reduce=zipped(['hits.txt','budget.txt']),memory=2)
if __name__=='__main__':
    targets=[12,13,14,14,14,15,15,15,16,16,16,17,17,18,19,19,19,20,20]
    items=[(7,L,t) for L,t in enumerate(targets,12)]+[(10,L,L) for L in range(15,22)]+[(10,20,19),(10,21,20)]
    anti('anti1',items)
