"""Generate specialized DFS loops. Each reached form must have score >= the root."""
from quartet_forms import *
from cloud import start,zipped,payload
def fmt(row):
    return ''.join(('%+d'%i)+'*v'+str(j) for j,i in enumerate(row) if i) or '0'
def generate(s):
    free,g=forms(s)
    g,p,seq=choose(s);iv=np.rint(np.linalg.inv(seq)).astype(int);assert np.array_equal(np.array(seq)@iv,np.eye(s+1))
    h=g@iv
    attach=[[] for _ in range(s+1)]
    for m in h:attach[max(np.flatnonzero(m.any(0)))].append('score[ix('+','.join(map(fmt,m))+')]<min')
    assert len(attach[2])==1 and attach[2][0]=='score[ix(+1*v0,+1*v1,+1*v2)]<min'
    def shift(j):return '(16*L'+fmt(iv[free.index(j)])+')%L' if j in free else '0'
    lines=[f'static void loop{s}(int root,int offset,int total,u64 *hits,u64 *tries){{',
           'int v0=root/L/L,v1=root/L%L,v2=root%L,min=score[root];',
           'for(int z=offset;z<L*L;z+=total){int v3=z/L,v4=z%L;']
    for j in range(4,s+1):
        if j>=5:lines.append(f'for(int v{j}=0;v{j}<L;v{j}++){{')
        if j==s:lines.append('(*tries)++;')
        if attach[j]:lines.append('if('+'||'.join(attach[j])+')continue;')
    lines+=['if((*hits)++<(u64)limit)printf("%d %d %d %d %d'+' %d'*2*s+'\\n",s,L,target,offset,root,'+','.join(shift(j) for j in range(2*s))+');','}'*(s-2)]
    return '\n'.join(lines)+'\n'
def launch(tag,items,limit=2000):
    d=Path('results/v2/search')/tag;d.mkdir(exist_ok=True)
    (d/'expand.h').write_text(generate(7)+generate(10))
    (d/'run.sh').write_text('''set -eu
gcc -O3 -march=native -pthread /tmp/constraint.c -o /tmp/search
'''+''.join(f'/tmp/search {s} {L} {t} "$XIPER_SHARD_INDEX" "$XIPER_SHARD_TOTAL" {limit} >> "$XIPER_RUN_OUT/hits.txt" 2>> "$XIPER_RUN_OUT/budget.txt"\n' for s,L,t in items))
    (d/'params.json').write_text(json.dumps(dict(items=items,limit=limit)))
    start(tag,['src/v2/constraint.c',d/'expand.h',d/'run.sh'],'sh /tmp/run.sh',minutes=60,reduce=zipped(['hits.txt','budget.txt']))
if __name__=='__main__':
    launch('csp1',[(s,L,L) for s in [7,10] for L in range(12 if s==7 else 16,31 if s==7 else 22)]+[(10,L,L-1) for L in range(19,22)]+[(7,L,L-1) for L in range(15,25)])
