from constraint import *
from completions import catalog
import json,base64,zlib,sys,math
def code(s):
    g=generate(s);free,_=forms(s);ll=g.splitlines()
    i=next(i for i,v in enumerate(ll) if v.startswith('if((*hits)'))
    cols=ll[i].split('root,')[1].rstrip(');').split(',')
    assert len(cols)==2*s
    expr=','.join(cols[k] for k in free)
    ll[i]='''(*hits)++;
int u[]={%s};
int r=finish6(u);if(r>0)simplified[offset]++;if(r!=2)continue;
'''%expr+ll[i].replace('(*hits)++','full[offset]++')
    return '\n'.join(ll)+'\n'
def launch6(s,tag,items,limit):
    d=Path('results/v2/search')/tag;d.mkdir(parents=True,exist_ok=True)
    (d/'expand.h').write_text('#include "six.h"\n'+code(s)+f'\n#define loop{17-s}(a,b,c,d,e) abort()\n')
    src=Path('src/v2/constraint.c').read_text().replace(' table();',' table();read6();').replace('tries,hits);','tries,hits,simplified[shard*4+id],full[shard*4+id]);').replace('%llu %llu\\n','%llu %llu %llu %llu\\n')
    (d/'extended.c').write_text(src)
    a=np.array(catalog(s),dtype='<i2').tobytes()
    tasks=base64.b64encode(zlib.compress(a,9)).decode()
    (d/'points').write_text(''.join(f'{i+1} {tasks}\n' for i in range(16)))
    (d/'params.json').write_text(json.dumps(dict(s=s,items=items,limit=limit)))
    (d/'run.sh').write_text('''set -eu
gcc -O3 -march=native -pthread /tmp/extended.c -o /tmp/search
set -- $XIPER_POINT
python3 -c 'import sys,base64,zlib,array;print(*array.array("h",zlib.decompress(base64.b64decode(sys.argv[1]))))' "$2" > /tmp/forms
'''+''.join(f'/tmp/search {s} {L} {goal} "$1" 16 {limit} < /tmp/forms >> "$XIPER_RUN_OUT/hits.txt" 2>> "$XIPER_RUN_OUT/budget.txt"\n' for L,goal in items))
    start(tag,[d/'extended.c','src/v2/six.h',d/'expand.h',d/'run.sh'],'sh /tmp/run.sh',d/'points',minutes=60,reduce=zipped(['hits.txt','budget.txt']),memory=2)
if __name__=='__main__':
    if sys.argv[1]=='ten':launch6(10,'six10',[(t,t) for t in (16,17,18,19,20,21)]+[(t,t-1) for t in (18,19,20,21)],150)
    if sys.argv[1]=='seven':launch6(7,'six7',[(t,max(12,min(t,math.ceil((5.4*14*t/6)**.5)))) for t in range(12,31)],300)
