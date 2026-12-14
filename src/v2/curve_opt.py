"""Exact fixed-k Pareto envelopes within the simple cubic cyclic class.
The negative certificates are small lists of nontrivial operators.
"""
from cubic_upper import *
from classify import support_sets,completions
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
ANCHORS={6:[168,196,224,252,280,306,324,342,360,378,396],
         8:[240,260,280,300,320,340,360,400]}
OUTFILE=CUBIC/'fixedk.json'
def gate(n,k):
    return max([12]+[13+j for j,x in enumerate(ANCHORS.get(k,[])) if n>=x])
def ranges():
    data={}
    for s in range(3,18):
        for u in range(3,s//2+1):
            for twin in (True,False):
                a=[]
                for L in range(12,421):
                    n=2*s*L
                    if n>420 or (u>4 and n>300):break
                    g=gate(n,2*u);cap=min(L,2+2*L//3) if twin else L
                    if n>=100 and g<=cap:a.append((L,g))
                if a:data[s,s-u,twin]=a
    return data

def repeated(s,r):
    # In a connected graph on more than 3+3 vertices no three equal
    # columns can occur. Equalities on a basis are equalities everywhere.
    # Allow repeated rows in the completion and up to two of each column.
    for n3 in range(s+1):
        n1=2*s-3*r+n3;n2=s-n1-n3
        if n1<0 or n1>2*r or n2<0:continue
        for copies in range(max(n1-r,0),n1//2+1):
            singles=[2]*copies+[1]*(n1-2*copies)+[0]*(r-n1+copies)
            assert len(singles)==r
            cols0=[(i,) for i,h in enumerate(singles) for _ in range(h)]
            caps=[3-h for h in singles]
            pool=[c for j in [2,3]for c in itertools.combinations(range(r),j)]
            def extend(i,cols):
                if len(cols)==s:
                    assert not any(caps)
                    rows=[sum(1<<j for j,U in enumerate(cols) if i in U)for i in range(r)]
                    span={0}
                    for row in rows:
                        if row in span:return
                        span.update([p^row for p in span])
                    opts=sorted(q for q in span if q.bit_count()==3)
                    need=[3-len(c)for c in cols]
                    pats=[tuple(j for j in range(s) if x>>j&1)for x in opts]
                    def fill(i,chosen):
                        rest=s-r-len(chosen)
                        if not rest:
                            assert not any(need)
                            yield tuple(rows+chosen);return
                        if max(need)>rest:return
                        for j in range(i,len(pats)):
                            if any(not need[l]for l in pats[j]):continue
                            for l in pats[j]:need[l]-=1
                            yield from fill(j,chosen+[opts[j]])
                            for l in pats[j]:need[l]+=1
                    yield from fill(0,[])
                    return
                k=2 if len(cols)<s-n3 else 3
                for j in range(i,len(pool)):
                    c=pool[j]
                    if len(c)!=k or (len(cols)>1 and c==cols[-2]) or any(not caps[l]for l in c):continue
                    for l in c:caps[l]-=1
                    yield from extend(j,cols+[c])
                    for l in c:caps[l]+=1
            yield from extend(0,cols0)

def distinct(s,r):
    for cols in support_sets(r,s):
        rows=[sum(1<<j for j,U in enumerate(cols)if i in U)for i in range(r)]
        yield from completions(rows,s)

def classification2():
    projections=read(OUT/'search/projections.json')
    possible={(6,3,True):'a6_3',(7,4,False):'g7_0',(9,6,False):'a9_28',(10,6,False):'g10_1'}
    out=[];keys=set()
    for key,lens in ranges().items():
        s,r,twin=key;cnt=0;hit=0
        assert not twin or (s,r) in [(6,3),(10,5)],key
        for rows in (repeated if twin else distinct)(s,r):
            cnt+=1
            a=np.array([[v>>j&1 for j in range(s)]for v in rows],np.uint8)
            assert (a.sum(0)==3).all() and (a.sum(1)==3).all()
            assert len(kernel(a))+1==1<<(s-r)
            if (min(len(set(map(bytes,t)))for t in [a,a.T])<s)!=twin:continue
            g=classify.graph(a)
            if not nx.is_connected(g):continue
            assert key in possible,(key,rows)
            ref=classify.graph(classify.base(projections[possible[key]]))
            assert nx.is_isomorphic(g,ref)
            hit+=1;keys.add(key)
        out.append([s,r,twin,cnt,hit,lens])
        print(key,cnt,hit,flush=True)
    assert keys==set(possible)
    return out
def requirement():
    for s,k in [(7,6),(10,8)]:
        for L,g in ranges()[s,s-k//2,False]:
            for v in bound_classes.enumerate_tuples(s,L,g):
                u=bound_classes.instance(s,L,v)
                yield [s,L,*v],quartet(u),g,(s,L,tuple(u['shifts']))
def produce():
    need={key:(t,spec,g) for t,spec,g,key in requirement()};found={}
    for f in ('ceiling','anti1'):
        for a in map(json.loads,open(OUT/f'search/{f}-exact.jsonl')):
            d=a['input'];key=(d['s'],d['L'],tuple(d['shifts']))
            if key in need:
                q=min(a['witnesses'],key=lambda p:p['d'])
                if q['d']<need[key][2]:found[key]=[need[key][0],q['sector'],q['support']]
    print(len(need),len(found),'remaining',len(need)-len(found),flush=True)
    missing=[k for k in need if k not in found]
    with ThreadPoolExecutor(2) as pool:
        for k,row in zip(missing,pool.map(short_cert,(need[k]for k in missing))):found[k]=row
    with open(CUBIC/'fixedk.jsonl','w')as fp:
        for k in need:print(json.dumps(found[k]),file=fp)
def verify_fixed(save=False,check_codes=True):
    proofs=classification2()
    # The high-Q verifier also checks each pair's explicit support and
    # the intersection-of-image property for this same six-row class.
    grp=defaultdict(dict)
    for v in map(json.loads,open(OUT/'search/pair-bounds.jsonl')):
        grp[v['L']][v['a'],v['b']]=v['d']
    for L,g in ranges()[6,3,True]:
        assert set(grp[L])==set(complete3.representatives(L)) and max(grp[L].values())<g
    assert ranges()[9,6,False]==[(23,23)]
    v=next(u for u in read(CUBIC/'parallel.json') if u['projection']=='a9_28' and u['L']==23)
    assert v['goal']==23 and v['reached_gate']==0
    # The earlier exhaustive replay already checks all its witnesses.
    for s,k in [(7,6),(10,8)]:
        for L,g in ranges()[s,s-k//2,False]:antipode.check_walk(L)
    counts=Counter()
    for item,w in zip(requirement(),map(json.loads,open(CUBIC/'fixedk.jsonl')),strict=True):
        check_cert(item[:3],w);counts[tuple(w[0][:2])]+=1
    if check_codes:
        # The restricted theorem needs all of its attaining examples.
        # A shorter or stronger mask may remove one from the global release.
        from release import V1,load_doc,compressed
        docs={}
        for row in [load_doc(n)for n in V1]+[read(f)for f in sorted((OUT/'codes').glob('qc_*.json'))]:
            if row['k'] not in ANCHORS:continue
            key=row['k'],row['d']
            if key not in docs or row['n']<docs[key]['n']:docs[key]=row
        for k,ns in ANCHORS.items():
            for d,n in enumerate(ns,12):
                row=docs[k,d];p=compressed(row)
                assert row['n']==n and row['distances']==dict(X=d,Z=d)
                assert all(c['excluded_through']==d-1 for c in row['certification'].values())
                assert row['weights']==row['degrees']=={'5':n}
                assert all(len({a for a,_ in col})==3 for col in p['columns'])
    ans=json.loads(json.dumps(dict(anchors=ANCHORS,projections=proofs,certificates=[[s,L,q]for (s,L),q in sorted(counts.items())])))
    if save:put(OUTFILE,ans)
    else:assert read(OUTFILE)==ans
    print('PASS two fixed dimensions',sum(counts.values()),flush=True)
if __name__=='__main__':
    if 'save'in sys.argv:produce()
    verify_fixed('save'in sys.argv,'trial'not in sys.argv)
