from mask_expand import *
from masks import *
import gzip
def plan(stream,index,width):
    rng=random.Random(192958)
    for j,line in enumerate(stream):
        n,r,s,i,sig,*v=map(int,line.split());x=v[:r];z=v[r:]
        deg=[[sum(t>>u&1 for t in side) for u in range(n)] for side in [x,z]]
        if any(sum(t>>u&1 for u in range(n) if b[u]==1)>=2 for side,b in zip([x,z],deg) for t in side):continue
        cnt=0
        for k,pairs in enumerate(pairings(x,z,rng,limit=18)):
            m=equations(x,z,pairs)
            if not m or not basis(m,101):continue
            cnt+=1
            if j%width==index:
                for p in sorted(set(max(a for a in [5,7,11,13,17,19,23,29,31,37,41,43] if a*n<=size) for size in [300,420])):
                    w=basis(m,p)
                    if not w:continue
                    q=w['nv'];size=p**q;key=j*10000+k*100+p
                    pr=random.Random(95637+key);o=pr.randrange(size);h=pr.randrange(1,size)
                    while h%p==0:h+=1
                    b=min(size,500000 if n==s+r else 95000)
                    cap=2 if s+r==n else 1
                    yield key,w,b,o,h,cap
            if cnt>=3:break
if __name__=='__main__':
    f=Path(os.environ['XIPER_RUN_IN'])/'0'/'hits.txt.b64'
    rows=gzip.decompress(base64.b64decode(f.read_bytes())).splitlines()
    for key,w,b,o,h,cap in plan(rows,int(os.environ['XIPER_SHARD_INDEX'])-1,16):
        six=cycles(w);bad=w['bad'];p=w['L'];q=w['nv']
        forms=[(1,*v) for v in bad]+[(t,*v) for v,t in sorted(six.items(),key=lambda z:-z[1])]
        print(key,p,q,len(bad),len(six),cap,0,p**q,o,h,b,*(i for a in forms for i in a))
