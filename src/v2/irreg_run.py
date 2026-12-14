import cloud,watch
from pathlib import Path
def submit(tag,m,cap):
    f=Path('results/v2/search')/tag;f.mkdir(exist_ok=True)
    pairs=[(a,b,cap) for a in range(2,m+1) for b in range(a,min(m+2,3*a//2)+1) if a+b<=2*m]
    # Keep the more expensive graph classes in separate processes.
    sizes=[1]*(min(len(pairs),16));bags=[[] for _ in sizes]
    for a,b,t in sorted(pairs,key=lambda p:-(4*p[0]+p[1])):
        j=sizes.index(min(sizes));bags[j].append((a,b,t));sizes[j]+=3**(a+b)
    (f/'points').write_text(''.join(' '.join(str(i) for p in bag for i in p)+'\n' for bag in bags))
    setup=Path('src/v2/getbases.sh').read_text().split('for n in ')[0]
    command=setup+'''
gcc -O3 -march=native -pthread /tmp/irregular.c -o /tmp/ifilter
set -- $XIPER_POINT
while [ "$#" -gt 0 ];do
  ./genbg -cq -D3 -d2 "$1" "$2" /tmp/graphs.g6
  /tmp/ifilter "$1" "$2" "$3" </tmp/graphs.g6 >> "$XIPER_RUN_OUT/hits.txt" 2>> "$XIPER_RUN_OUT/budget.txt"
  rm /tmp/graphs.g6
  shift 3
done'''
    cloud.start(tag,['src/v2/irregular.c'],command,f/'points',reduce=cloud.zipped(['hits.txt','budget.txt']),minutes=40,memory=2)
    watch.fetch(tag)
if __name__=='__main__':submit('irregular',10,540)
