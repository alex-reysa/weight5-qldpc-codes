"""Construct and classify structured plus unconstrained weight-five binary masks."""
from masks import *
def ring(s,f):
    # X=[A,I+R], Z=[I+R^-1,A^T]. General edge pairings need not preserve the product.
    x=tuple(mask([(i+d)%s for d in f]+[s+i,s+(i+1)%s]) for i in range(s))
    z=tuple(mask([i,(i-1)%s]+[s+(i-d)%s for d in f]) for i in range(s))
    return x,z
def blocks(r,f,flips):
    s=2*r
    a=[[] for _ in range(s)]
    for i in range(s):
        a[i]=[2*((i//2+d)%r)+(i%2^flips[i//2][j]) for j,d in enumerate(f)]
        assert len(set(a[i]))==3
    x=tuple(mask(a[i]+[s+i,s+(i^1)]) for i in range(s))
    z=tuple(mask([s+j for j in range(s) if i in a[j]]+[i,i^1]) for i in range(s))
    return x,z
def brank(x):
    piv={}
    for r in x:
        while r:
            j=(r&-r).bit_length()
            if j not in piv:piv[j]=r;break
            r^=piv[j]
    return len(piv)
def masks(seed=393221):
    rng=random.Random(seed)
    for s in range(3,15):
        for f in it.combinations(range(1,s),2):
            yield 'ring',*ring(s,(0,*f))
    for r in range(2,8):
        for t in range(4):
            yield 'double',*blocks(r,(0,0,1),[[0,1,rng.randrange(2)] for i in range(r)])
        if r>=3:
            for t in range(8):
                f=(0,*rng.sample(range(1,r),2))
                yield 'sparse',*blocks(r,f,[[rng.randrange(2) for _ in range(3)] for i in range(r)])
    for s,extra in [(3,0),(4,0),(5,0),(6,0),(5,1),(6,1)]:
        for rare in range(2):
            for _ in range(20 if s<5 else 120):
                for x,z in gen(s,extra,rng,rare,s):yield 'random',x,z
def pool(seeds,seed=374191):
    rng=random.Random(seed);found=set()
    for tag,x,z in seeds:
        if (x,z) in found:continue
        found.add((x,z));cnt=0
        for pairs in pairings(x,z,rng,limit=12):
            m=equations(x,z,pairs)
            if not m:continue
            v=basis(m,101)
            if not v:continue
            n=m['n'];k0=n-brank(x)-brank(z)
            cnt+=1
            yield dict(tag=tag,x=x,z=z,pairs=pairs,k0=k0,nv=v['nv'],n=n,n4=sum((a&b).bit_count()==4 for a in x for b in z))
            if cnt==4:break
if __name__=='__main__':
    out=list(pool(masks()))
    print(len(out),Counter((v['tag'],v['k0'],v['nv']) for v in out))
    d=Path('results/v2/search/masks');d.mkdir(exist_ok=True)
    (d/'templates.json').write_text(json.dumps(out))
