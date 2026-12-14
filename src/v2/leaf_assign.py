"""Assign partner types before matching the erased doubles.
Type 1 targets a zero coordinate class in the projected cokernel,
type 2 a nonzero class. Status 0 leaves a singleton unmatched.
"""
from leaf_join import *
from collections import defaultdict
from functools import lru_cache
import sys,math

def local(m):
    leaves=tuple(np.flatnonzero(m.sum(0)==1).tolist())
    active=tuple(int(any(w>>j&1 for w in kernel(m)))for j in leaves)
    classes=[tuple(i for i,k in enumerate(leaves) if m[row,k])for row in range(len(m))]
    W=np.array([[w>>j&1 for j in range(len(m))]for w in kernel(m.T)],int).reshape(-1,len(m))
    tasks=[]
    for q,t,h in winding.words(m,limit=m.shape[1]):
        if len(h)>3:continue
        hit=tuple(i for i,j in enumerate(leaves) if j in q)
        T=tuple(e[:2]for e in t);H=tuple(e[:2]for e in h)
        rows=[z[-1]for z in h]
        masks=tuple(v for v in itertools.product(range(2),repeat=len(rows)) if (W[:,rows]@v%2).any())
        tasks.append((hit,(len(q),T,H,masks)))
    return leaves,active,classes,tasks
@lru_cache(None)
def data(desc):
    return local(np.array(desc,dtype=np.uint8))
@lru_cache(None)
def typed_bound(key,states,L):
    w,T,H,masks=key
    loops=tuple(i for i in states if i)
    if not H and not loops:return w
    h=len(H)+len(loops)
    if h>3 or (2*L)**h>2800000:return L
    # Each loop has only one nonzero generator, independent of the
    # vertex to which the loop is attached.
    G=np.array(winding.signed(T,H+((0,0),)*len(loops),(0,)*h))
    S=tuple(sorted({min(tuple(l.tolist()),tuple(-l))for l in G.T if any(l)}))
    masks=list(v+(0,)*len(loops)for v in masks)
    bad=[]
    for j,b in enumerate(loops):
        if b==2:
            bad.append(len(H)+j)
            masks.append(tuple(int(i==bad[-1])for i in range(h)))
    tab=winding.table((w,S,tuple(masks)),L)
    for i in bad:
        d=np.arange(L).reshape(tuple(L if k==i else 1 for k in range(h)))
        # Boundary of an interval on one leaf plus the full partner.
        tab=np.minimum(tab,2+L-np.minimum(d,L-d))
    return int(tab.max())

@lru_cache(60000)
def choices(desc,L,g):
    leaves,active,classes,tasks=data(desc);z=[]
    opts=[]
    for c in classes:
        if not c:continue
        opts.append([tuple(zip(c,t))for t in itertools.combinations_with_replacement(range(3),len(c))])
    for spec in itertools.product(*opts):
        p=[0]*len(leaves)
        for grp in spec:
            for j,t in grp:p[j]=t
        for ids,key in tasks:
            if typed_bound(key,tuple(sorted(p[j]for j in ids)),L)<g:break
        else:
            cnt=[0]*4;groups=[[]for _ in cnt]
            for j,v,a in zip(leaves,p,active):
                if v:
                    k=2*a+v-1;cnt[k]+=1;groups[k].append(j)
            z.append((tuple(cnt),tuple(tuple(w) for w in groups)))
    return z
def desc(m):return tuple(map(tuple,m.tolist()))
def transpose(t):return (t[0],t[2],t[1],t[3])
def viable(blocks,ls):
    A=tuple(desc(m)for m in blocks);B=tuple(desc(m.T)for m in blocks)
    p=sum(map(len,A))+sum(map(len,B))
    for L,g in ls:
        # If the total number of possible matched leaves is small
        # on either side we can prune while merging the components.
        X=[choices(d,L,g)for d in A]
        if not all(X):continue
        Y=[choices(d,L,g)for d in B]
        if not all(Y):continue
        sums=[]
        for v in (X,Y):
            u={(0,0,0,0)}
            for opts in v:
                counts={x[0]for x in opts}
                u={tuple(a+b for a,b in zip(w,c))for w in u for c in counts}
            sums.append({x for x in u if sum(x)>=max(1,len(blocks)-1)})
        target=sums[0]&set(map(transpose,sums[1]))
        if target:yield L,g,X,Y,target

def trial():
    p=loadparts();n=Counter();s=Counter();upper=0;large=Counter()
    for ids,ls in packing(p):
        for blocks,a,b in oriented(p,ids):
            count=len(ids);yes=False
            for L,g,X,Y,target in viable(blocks,ls):
                yes=True;s[count]+=1
                for c in target:
                    num=math.prod(factorial(i)for i in c);upper+=num
                    large[(sum(map(sum,[m.shape for m in blocks])),c)]+=num
            n[count]+=yes
    print(n,s,upper,large.most_common(8),flush=True)
    print(typed_bound.cache_info(),choices.cache_info())
if __name__=='__main__':trial()

def join_counts(X,cc,offsets):
    # Each side lists leaves grouped by the two coordinate-class bits.
    for opt in itertools.product(*X):
        if tuple(map(sum,zip(*(cnt for cnt,groups in opt))))!=cc:continue
        yield [tuple(int(j+b) for (_,g),b in zip(opt,offsets)for j in g[i])for i in range(4)]
def complete(parts,trace=None):
    for ids,ls in packing(parts):
        for blocks,a,b in oriented(parts,ids):
            m=block_diag(*blocks)
            if trace is not None:trace['orientations']+=1
            for L,g,X,Y,target in viable(blocks,ls):
                if trace is not None:trace['matched_types']+=1
                cx=np.cumsum([0]+[z.shape[1]for z in blocks])[:-1]
                ry=np.cumsum([0]+[len(z)for z in blocks])[:-1]
                for c in sorted(target):
                    for x in join_counts(X,c,cx):
                        for y in join_counts(Y,transpose(c),ry):
                            cols=[j for w in x for j in w]
                            for u in itertools.product(*(itertools.permutations(y[j]) for j in (0,2,1,3))):
                                rows=[i for w in u for i in w]
                                if m[rows,cols].any():continue
                                z=m.copy();z[rows,cols]=2
                                if not nx.is_connected(nx.from_numpy_array(z.T@z)):continue
                                if trace is not None:trace['restored']+=1
                                if all((t.sum(0)==3).all()for t in (z,z.T)):continue
                                assert any((z==2).flat)
                                if trace is not None:trace['irregular']+=1
                                yield z,L,g
