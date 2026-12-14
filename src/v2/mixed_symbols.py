"""Short symbolic logical witnesses over finitely many Laurent monomials.
After a forest gauge, evaluate an integer vector u as the dot product
of u with all chord shifts. Site (j,u,b) is the physical position
eval(u)+b*s modulo N_j*s. The same address denotes the s-site interval
starting there. Each primitive horizontal map acts on sites and such
intervals by the identical binary matrix, plus a translation by one
chord shift or zero. Therefore symbolic cancellation suffices even at
scales for which several addresses happen to coincide.
"""
from mixed_atoms import *
def tree(M,N,mat):
    comp=list(range(len(M)+len(N)))
    links=[];r=0
    for size,i,j in sorted([(gcd(M[i],N[j]),i,j)for i,j,w in mat for _ in range(w)],reverse=True):
        a,b=comp[i],comp[len(M)+j]
        if a==b:
            links.append((i,j,r));r+=1
        else:
            links.append((i,j,-1));comp=[a if x==b else x for x in comp]
    return links,r

def space(M,N,mat,depth=1):
    edges,r=tree(M,N,mat)
    assert r>=1
    E,F=arrays(M,N,mat)
    coeff=kernel(F.T%2)
    # Powers are encoded in separate 4-bit fields. Positive unit
    # translations do not carry into adjacent fields in this box.
    offsets=[sum((1<<(i*4))*v for i,v in enumerate(c))for c in product(range(depth+1),repeat=r)]
    m=sum(M);n=sum(N)
    slots={};sites=[];blocks=[]
    def start(h):
        if h not in slots:slots[h]=len(slots)*m
        return slots[h]
    for j,width in enumerate(N):
        tab=[[]for u in range(width)]
        for i,t,k in edges:
            if j!=t:continue
            g=gcd(width,M[i]);d=1<<(k*4) if k>=0 else 0
            for b in range(width):
                v=sum(1<<(sum(M[:i])+u)for u in range(b%g,M[i],g))
                tab[b].append((d,v))
        for b,row in enumerate(tab):
            sites.append((j,b,row))
    cols=[]
    for o in offsets:
        for j,b,row in sites:
            col=0
            for u,v in row:col^=v<<start(o+u)
            cols.append((col,1<<j))
    # For interval columns one can quotient the outputs by every
    # all-ones fibre separately at every formal position. Remember the
    # pairing with ker F^T, which detects the resulting vertical class.
    masks=[]
    for i,size in enumerate(M):
        v=((1<<size)-1)<<sum(M[:i])
        mom=sum(1<<t for t,w in enumerate(coeff)if w>>i&1)
        for s in slots.values():masks.append((v<<s,mom))
    return cols,masks
def kernel_bound(C,T):
    # Eliminate all-output fibres first, then eliminate the inputs.
    # The weight of the solution need only count input symbols.
    table={};good=[];neutral=[]
    for j,(col,mask)in enumerate(C):
        r=(1<<j)
        while col:
            pivot=col.bit_length()-1
            if pivot not in table:
                table[pivot]=(col,mask,r);break
            y,a,z=table[pivot];col^=y;mask^=a;r^=z
        if not col:
            if mask:good.append((mask,r))
            else:neutral.append(r)
    if not good:return 1000
    val=1000
    for i,(m,r)in enumerate(good):
        z=r>>T
        val=min(val,z.bit_count())
        if val<=2:return val
        if i<48:
            for k,w in good[:i]:
                if k!=m:val=min(val,(z^(w>>T)).bit_count())
            for w in neutral[:144]:val=min(val,(z^(w>>T)).bit_count())
    return val

def estimate(row,depth=1):
    M,N,mat=(row[p]for p in ('M','N','mat'))
    best=1000
    for A,B,T in [(M,N,mat),(N,M,[[j,i,t]for i,j,t in mat])]:
        C,V=space(A,B,T,depth)
        h=kernel_bound(C,0)
        if h<12:return h
        e=2*kernel_bound(V+[(v,0)for v,m in C],len(V))
        if e<12:return e
        best=min(best,h,e)
    return best
def check_symbolic(p,save=False):
    rows=read(DIR/f'left{p}.json');b=Counter();keep=[]
    for j,r in enumerate(rows):
        q=estimate(r)
        data=[(s,g)for s,g in r['scales']if q>=g]
        if not data:continue
        keep.append(dict(r,scales=list(map(list,data)),limit=q))
        b[sum(t[2]for t in r['mat'])-p+1]+=len(data)
    print('Laurent',p,len(rows),len(keep),sum(b.values()),b,Counter(v['k']for v in keep),flush=True)
    fn=DIR/f'formal{p}.json'
    if save:put(fn,keep)
    else:assert read(fn)==keep
if __name__=='__main__':
    for p in range(3,11):check_symbolic(p,'save'in sys.argv)
