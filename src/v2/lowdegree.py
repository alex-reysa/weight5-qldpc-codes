"""An additional finite high-Q test for *irregular* simple cycle products."""
import cloud,watch
from codes import *
from math import isqrt
def gate(a,b,k,L):
    n=(a+b)*L
    return max(12,1+isqrt(n*(18 if n<=300 else 22)//(3*k)))
def cases():
    for p in range(3,36):
        for a in range(1,p//2+1):
            b=p-a
            for r in range(1,a+1):
                k=p-2*r
                if b>2*r+1 or k<=0:continue
                if any(p*L>=100 and L>=gate(a,b,k,L) for L in range(12,420//p+1)):
                    yield r,a,b
def launch(tag='lowdegree'):
    dest=OUT/'search'/tag;dest.mkdir(parents=True,exist_ok=True)
    bags=[[]for i in range(16)]
    for i,u in enumerate(sorted(cases(),reverse=True)):bags[i%16].append(u)
    ps=dest/'points';ps.write_text(''.join(' '.join(str(u)for row in b for u in row)+'\n' for b in bags))
    setup=Path('src/v2/getbases.sh').read_text().split('for n in ')[0].replace('genbg geng','genbg shortg')
    cmd=setup+"""
gcc -O3 -march=native -pthread /tmp/lowdegree.c -o /tmp/low
set -- $XIPER_POINT
touch "$XIPER_RUN_OUT/hits.txt"
while [ "$#" -gt 0 ];do
  r="$1";a="$2";b="$3"
  bash -e -o pipefail -c "./genbg -cq -d1:1 -D3:3 $r $b | /tmp/low $r $a $b 2>>$XIPER_RUN_OUT/budget.txt > /tmp/list.g6"
  if [ -s /tmp/list.g6 ];then
    ./shortg -q /tmp/list.g6 /tmp/unique.g6
    sed "s/^/$r $a $b /" /tmp/unique.g6 >>"$XIPER_RUN_OUT/hits.txt"
  fi
  shift 3
done"""
    assert len(cloud.payload(['src/v2/lowdegree.c'],cmd))<8192
    return cloud.start(tag,['src/v2/lowdegree.c'],cmd,ps,16,50,reduce=cloud.zipped(['budget.txt','hits.txt']),memory=3)
if __name__=='__main__':
    print('cases',len(list(cases())),flush=True)
    if 'launch' in sys.argv:launch()
