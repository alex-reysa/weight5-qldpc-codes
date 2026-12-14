from masks import *
import zlib,base64,os
def cycles(v):
    p=v['L'];d=v['nv'];N=v['mx']
    e={(i,j):w for i,j,*w in v['edges']}
    a=[{j for i,j in e if i==r} for r in range(N+v['mz'])]
    count=Counter()
    for lo,hi in ((0,N),(N,len(a))):
        for i,j,k in it.combinations(range(lo,hi),3):
            for x,y,z in it.product(a[i]&a[j],a[j]&a[k],a[k]&a[i]):
                if x==y or x==z or y==z:continue
                w=tuple((h-g+u-vv+b-c)%p for h,g,u,vv,b,c in zip(e[i,x],e[j,x],e[j,y],e[k,y],e[k,z],e[i,z]))
                if not any(w):continue
                t=next(q for q in w if q)
                if math.gcd(t,p)==1:w=tuple(q*pow(t,-1,p)%p for q in w)
                count[w]+=1
    return count
if __name__=='__main__':
    for t,x,z,pairs,js in json.loads(zlib.decompress(base64.b64decode(os.environ['XIPER_POINT']))):
        sys=equations(x,z,pairs)
        for i,p,budget,cap in js:
            w=basis(sys,p);n=w['nv'];size=p**n
            pr=random.Random(32285+t*1000+p);offset=pr.randrange(size);step=pr.randrange(1,size)
            while math.gcd(step,size)!=1:step+=1
            cycles6=cycles(w);bad=w['bad'];assert len(bad)+len(cycles6)<=3000
            head=[i,p,n,len(bad),len(cycles6),cap,0,size,offset,step,budget]
            f=[(1,*v) for v in bad]+[(t,*v) for v,t in sorted(cycles6.items(),key=lambda z:-z[1])]
            print(*head,*(i for a in f for i in a))
