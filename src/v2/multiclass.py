"""Sorted rank bases for cubic incidence arrays with parallel edges.

Represent M as a binary matrix. Its degrees are one or three. The vertices
of degree one on the two sides must be matched by the double incidences.
"""
from double_bound import *
import itertools as it, networkx as nx
import sys,time
from functools import lru_cache
D=Path('results/v2/search')
def ranges():
    # Each connected component of parity support in this branch has a leaf.
    for s in range(2,18):
        for r in range((s+1)//2,s):
            k=2*(s-r)
            gs=[(L,gate(s,k,L)) for L in range(12,210//s+1) if gate(s,k,L)<=L]
            if gs:yield s,r,gs
def unit_vectors(h,t):
    # Every degree-one row is supported at one of the first t columns.
    for counts in it.combinations_with_replacement((1,2,3),t):
        if sum(counts)==h:yield counts[::-1]
def shapes(s,r,h,counts,twins):
    t=len(counts);u=r-t;y=s-t
    choices=[c for c in it.combinations_with_replacement(range(4),u)
              if sum(c)<=y and (twins or sum(x for x in c if x>1)<=h) and
              2*y-sum(c)<=3*u]
    if not choices:return
    pairs=list(it.combinations(range(u),2));tri=list(it.combinations(range(u),3))
    for single in choices:
        caps=[3-v for v in single]
        anchors=[];entries=[]
        def rest(n,th,prev):
            if n==0:
                assert not any(caps)
                yield tuple(anchors+[(j,) for j,x in enumerate(single)for _ in range(x)]+entries)
                return
            if max(caps,default=0)>n:return
            pool=pairs if n>th else tri
            for i in range(prev,len(pool)):
                e=pool[i]
                if not all(caps[j] for j in e):continue
                for j in e:caps[j]-=1
                entries.append(e)
                yield from rest(n-1,min(n-1,th),0 if n==th+1 else i+int(not twins))
                entries.pop()
                for j in e:caps[j]+=1
        def anc(i):
            n=y-sum(single)
            if sum(caps)<2*n or sum(caps)>3*n+sum(3-q for q in counts[i:]):return
            if i==t:
                yield from rest(n,sum(caps)-2*n,0);return
            for j in range(4-counts[i]):
                for e in it.combinations(range(u),j):
                    if i and counts[i]==counts[i-1] and e<anchors[-1]:continue
                    if not all(caps[k] for k in e):continue
                    for k in e:caps[k]-=1
                    anchors.append(e);yield from anc(i+1);anchors.pop()
                    for k in e:caps[k]+=1
        yield from anc(0)
def extend(s,r,h,unit,cols,twins):
    t=len(unit);u=r-t
    vals=[sum(1<<j for j,c in enumerate(cols)if i in c)for i in range(u)]
    assert all(w.bit_count()==3 for w in vals) and len(cols)==s
    span=list(range(1<<t))
    for row in vals:
        if row in span:return
        span+=[w^row for w in span]
    rows=[1<<i for i,w in enumerate(unit)for _ in range(w)]+vals
    if len(rows)>s:return
    groups=defaultdict(list)
    for i in range(t,s):groups[cols[i]].append(i)
    if not twins and any(len(g)>1 and len(cols[g[0]])>1 for g in groups.values()):return
    caps=[3-sum((row>>j)&1 for row in rows)for j in range(s)]
    assert min(caps)>=0
    if not twins:
        # A pair of identical projected columns can only be degree one.
        for g in groups.values():
            if len(g)>1:
                for j in g:caps[j]=0
    more=sorted((v,[j for j in range(s) if (v>>j)&1])for v in span if v.bit_count()==3 and (twins or v not in vals))
    def choose(prev):
        k=s-len(rows)
        if k==0:
            weights=[sum((v>>j)&1 for v in rows)for j in range(s)]
            if weights.count(1)!=h or weights.count(3)!=s-h:return
            t2=len({next(i for i,v in enumerate(rows) if v>>j&1)for j,z in enumerate(weights)if z==1})
            if t2>t:return
            yield tuple(rows);return
        if not twins and len(more)-prev<k:return
        # Weight two must be completed, while weight one may stay a leaf.
        if sum(z==1 for z in caps)>3*k or sum(min(z,k) for z in caps)<3*k:return
        for i in range(prev,len(more)):
            row,places=more[i]
            if any(caps[j]==0 for j in places):continue
            rows.append(row)
            for j in places:caps[j]-=1
            yield from choose(i+int(not twins))
            for j in places:caps[j]+=1
            rows.pop()
    yield from choose(0)
def components(rows,s):
    a=set(range(s));out=[]
    while a:
        b={min(a)};q=0
        while True:
            v=q
            for i in b:q|=rows[i]
            if q==v:break
            b={i for i,p in enumerate(rows) if p&q}
        if all(rows[i].bit_count()==3 for i in b)and len(b)==q.bit_count():return
        a-=b
        out.append(b)
    return out
def asmat(rows,s):
    return np.array([[v>>j&1 for j in range(s)] for v in rows],np.uint8)
def link(m):
    g=nx.Graph()
    for i,j in np.argwhere(m!=0):g.add_edge(int(i),int(j)+len(m),w=int(m[i,j]))
    return g
def same(g,h):return nx.is_isomorphic(g,h,edge_match=lambda a,b:a['w']==b['w'])
def keys(m):
    # Sorting the colored neighbourhood degrees is a cheap invariant.
    u=m.sum(0);v=m.sum(1)
    r=tuple(sorted(tuple(sorted(u[t!=0]))for t in m))
    t=tuple(sorted(tuple(sorted(v[t!=0]))for t in m.T))
    return tuple(sorted((t,r)))
def classes(s,r,gates,stats):
    twins=any(g<=2+2*L//3 for L,g in gates)
    seen=defaultdict(list)
    for t in range(1,min(r,(3*r-s)//2)+1):
        for h in range(t,min(s-r+t,3*t)+1):
            for unit in unit_vectors(h,t):
                for cols in shapes(s,r,h,unit,twins):
                    stats['shapes']+=1
                    for rows in extend(s,r,h,unit,cols,twins):
                        stats['chambers']+=1
                        if not components(rows,s):continue
                        m=asmat(rows,s)
                        assert info(m)[0]==2*(s-r)
                        if triple(m) and not twins:continue
                        group=seen[keys(m)]
                        a=link(m)
                        node={i:i//s for i in range(2*s)};nx.set_node_attributes(a,node,'side')
                        if any(nx.is_isomorphic(a,b,node_match=lambda u,v:u==v)for b in group):continue
                        group.append(a);stats['classes']+=1
                        yield m
def full():
    book={};least=time.monotonic()
    for s,r,gates in ranges():
        st=Counter()
        v=[p.tolist() for p in classes(s,r,gates,st)]
        print(s,r,st,round(time.monotonic()-least,2),flush=True)
        book[s,r]=v
    return {str(s)+'-'+str(r):v for (s,r),v in book.items()}
if __name__=='__main__':
    v=full()
    (D/'multi-classes.json').write_text(json.dumps(v))
def restore(m):
    # Leaves sharing a neighbour are indistinguishable before matching.
    def group(a):
        return sorted((int(a[i].argmax()),int(i)) for i in np.flatnonzero(a.sum(1)==1))
    rows=group(m);cols=group(m.T)
    assert len(rows)==len(cols)>0
    model=m.copy();used=set()
    def dfs(t,prev):
        if t==len(rows):
            if nx.is_connected(link(model)):yield model.copy()
            return
        tag,i=rows[t]
        floor=prev if t and rows[t-1][0]==tag else -1
        tried=set()
        for c,j in cols:
            if c<floor or j in used or c in tried or model[i,j]:continue
            tried.add(c);used.add(j);model[i,j]=2
            yield from dfs(t+1,c)
            used.remove(j);model[i,j]=0
    yield from dfs(0,0)
def filter_all(classes):
    summary=[];choices=[]
    for s,r,gs in ranges():
        key=f'{s}-{r}';data=classes[key];stats=Counter()
        for u in data:
            a=np.array(u,np.uint8)
            for m in restore(a):
                stats['arrays']+=1
                assert np.all(m.sum(0)==3) and np.all(m.sum(1)==3)
                t=triple(m);p=pairdata(m)
                for L,g in gs:
                    if t and g>2+2*L//3:continue
                    stats['tests']+=1
                    if possible(p,L,g):
                        stats['open']+=1
                        choices.append([m,L,g])
        summary.append([s,r,len(data),stats])
    return summary,choices
def compare(choices):
    old=json.loads((D/'double-filters.json').read_text())
    seen=set()
    for m,L,g in choices:
        ids=[k for k,d in old.items() if L in d[-1] and same(link(m),link(np.array(d[-2],np.uint8)))]
        assert len(ids)==1,(m,L,g)
        seen.add((ids[0],L))
    assert seen=={(k,L)for k,v in old.items() for L in v[-1]}
    return seen
