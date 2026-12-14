"""Screen possible parity components before assigning the double incidences."""
from leaf_components import *
import winding,itertools
from bases import kernel

@lru_cache(None)
def options(r,p):
    return sorted(set((L,g)for R,P in totals(False)if r<=R and 2*(R-r)<=P-p<=4*(R-r) for L,g in gates(R,P)))

def local_words(m):
    for a in (m,m.T):
        d=np.count_nonzero(a,axis=0)
        for v in kernel(a):
            q=[j for j in range(a.shape[1])if v>>j&1]
            z=a[:,q];nn=np.count_nonzero(z,axis=1)
            plus=int(np.count_nonzero(d[q]==1))
            h=int(np.count_nonzero(nn))-len(q)+1
            if h+plus>3:continue
            if len(q)>2:
                r=z.T@z;seen=r[0]!=0
                while True:
                    y=r[seen].any(axis=0)
                    if (y==seen).all():break
                    seen=y
                if not seen.all():continue
            assert h>=0
            # h=0,1,2. A spanning tree leaves h chords. Use L/2 per
            # chord or the sharper bound in the triply shared case.
            yield len(q),h+plus,len(q)==2 and h==2 and not plus

def parts(book):
    total=[]
    for (r,a,b),counts,gg in book:
        ls=options(r,a+b)
        if not ls:continue
        for g in gg:
            m=matrix(g.encode(),(r,a,b))
            c=sum(int((np.count_nonzero(x,axis=0)==1).sum())for x in (m,m.T))
            assert c>=1
            if c==1 and all(r==R for R,P in totals(False)if r<=R and 2*(R-r)<=P-(a+b)<=4*(R-r)):continue
            opts=ls
            for w,h,twin in local_words(m):
                if h>1 and not twin:continue
                opts=[(L,g) for L,g in opts if w+(2*L//3 if twin else h*(L//2))>=g]
                if not opts:break
            if opts:total.append([r,g,m,opts])
    return total
def counts(v):
    print('viable',len(v),'rank',Counter(r for r,g,m,opts in v),'tests',sum(len(opts)for r,g,m,opts in v),flush=True)
    print('top',Counter((r,sum(m.shape))for r,g,m,o in v).most_common(10),flush=True)
if __name__=='__main__':
    v=parts(read(D/'basis.json'));counts(v)
    put(D/'trial.json',[[r,g,m.tolist(),o] for r,g,m,o in v])

def projected(m,external=None):
    # For each marked leaf, a possible double endpoint contributes
    # one loop in the occurrence graph. A missing loop can be modelled
    # by zero displacement. Different loops always have distinct endpoints.
    for i,a in enumerate((m,m.T)):
        d=np.count_nonzero(a,axis=0)
        W=np.array([[w>>j&1 for j in range(len(a))]for w in kernel(a.T)],int).reshape(-1,len(a))
        for q,t,h in winding.words(a,limit=a.shape[1]):
            ids=[j for j,s in enumerate(q)if d[s]==1 and (external is None or q[j]in external[i])]
            if len(h)+len(ids)>3:continue
            chords=[z[:2]for z in h]+[(j,j)for j in ids]
            if not chords:
                yield (len(q),(),())
                continue
            G=np.array(winding.signed(tuple(e[:2]for e in t),tuple(chords),(0,)*len(chords)))
            S=tuple(sorted({min(tuple(l.tolist()),tuple(-l))for l in G.T if any(l)}))
            rows=[z[-1]for z in h]
            if external is not None:rows.extend(external[i][q[j]] for j in ids)
            masks=tuple(v+(0,)*(len(chords)-len(rows))for v in itertools.product(range(2),repeat=len(rows))
                    if (W[:,rows]@v%2).any())
            yield len(q),S,masks
@lru_cache(None)
def cap(key,L):
    w,S,masks=key
    if not S:return w
    if (2*L)**len(S[0])>2800000:return L
    return int(winding.table(key,L).max())
def upper(opts,m,external=None):
    for key in projected(m,external):
        opts=[(L,g)for L,g in opts if cap(key,L)>=g]
        if not opts:break
    return opts
def better(parts):
    out=[]
    for r,t,m,ls in parts:
        opts=upper(ls,m)
        if opts:out.append([r,t,m,opts])
    return out

def trial():
    v=[[r,g,np.asarray(m,np.uint8),o]for r,g,m,o in read(D/'trial.json')]
    out=better(v);counts(out)
    print(Counter((r,sum(m.shape))for r,g,m,o in out))
    put(D/'trial2.json',[[r,g,m.tolist(),o]for r,g,m,o in out])
