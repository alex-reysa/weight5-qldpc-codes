"""Independent one-hot proof of the exact number of nonuniform hook pairs.

An assignment chooses a mode for each physical check and one template
per fibre. A mismatch has unit cost. Logical supports restrict the sum
of installed pairs on each translate, independently of all templates.
"""
from general_proof import *
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
from time import monotonic
from hybrid_orbit import permute
from pathlib import Path

R=DIR/PEAK/'refine'
def best(k):
    pattern=[(4,),(0,),(0,),(1,4),(0,),(4,),(0,4),(1,),(0,4)] if k=='X' else \
            [(9,),(7,),(7,),(8,),(7,),(7,9),(8,9),(9,),(7,9)]
    common=9 if k=='X' else 0
    return {tuple(tuple(sorted([common,t[(j+b)%len(t)]])) for t,b in zip(pattern,phases)
                  for j in range(22))for phases in product(*(range(len(t)) for t in pattern))}
def mismatch(o,L):
    from collections import Counter
    return sum(L-max(Counter(o[i:i+L]).values()) for i in range(0,len(o),L))
def dual(n=PEAK):
    _,C,S,L,m,sets,Ms=case(n,'X')
    tau=next(v for flip,v in permute(n)if flip)
    assert set(tau)==set(range(2*m))
    assert sorted(map(bytes,C[:,tau]))==sorted(map(bytes,S))
    assert sorted(map(bytes,S[:,tau]))==sorted(map(bytes,C))
    # Check every pair in both layouts, including equality and
    # inequality of modes within each fibre.
    ins=layout(n,'X')[3]
    target={h:v for v,h in layout(n,'Z')[3].items()}
    assert len(ins)==len(target)==10*m
    trans={}
    for (i,t),pair in ins.items():
        j,u=target[tuple(sorted(int(tau[v])for v in pair))]
        assert trans.setdefault(('row',i),j)==j
        assert trans.setdefault(('mode',i//L,t),(j//L,u))==(j//L,u)
    assert len({trans['row',i]for i in range(m)})==m
    assert len({trans['mode',i,t]for i in range(m//L)for t in range(10)})==10*m//L
    if n!=PEAK:return
    image=set()
    for q in best('X'):
        w=[None]*m
        for i,choice in enumerate(q):
            w[trans['row',i]]=tuple(sorted(trans['mode',i//L,t][1]for t in choice))
        image.add(tuple(w))
    assert image==best('Z')

def build(n,k,rows,b,style='onehot',tag=False):
    d,C,S,L,m,_,_=case(n,k)
    pairs,modes,terms,ins,_=layout(n,k)
    assert m==9*L
    # One choice per physical check and nine additional centre choices.
    # Exactly one indicator is true among fifteen. A pair is installed
    # iff the chosen mode includes it.
    f=[];var=0
    def alloc(size):
        nonlocal var
        var+=size
        return list(range(var-size+1,var+1))
    def unit(ids):
        f.append(ids)
        for a,q in combinations(ids,2):f.append([-a,-q])
    choices=[alloc(15)for i in range(m)]
    centers=[alloc(15)for i in range(9)]
    mismatch=alloc(m)
    for row in choices+centers:unit(row)
    gate={}
    for i,row in enumerate(choices):
        for t in range(10):
            q,=alloc(1);gate[ins[i,t]]=q
            active=[l for l,s in zip(row,modes)if t in s]
            f.append([-q]+active)
            for l in active:f.append([-l,q])
        for q,z in zip(row,centers[i//L]):
            f.append([-q,z,mismatch[i]])
            f.append([-q,-z,-mismatch[i]])
    lim=CardEnc.atmost(mismatch,bound=b,top_id=var,encoding=EncType.seqcounter)
    var=lim.nv;f.extend(lim.clauses)
    # One label per logical. Repetitions of an already generated clause
    # may safely be dropped.
    seen=set();tags=[];order=[]
    for hidx,(a,h)in enumerate(rows):
        w=set(a)
        assert len(a)==len(w)
        for v in h:w.symmetric_difference_update(v)
        support(C,S,sorted(w))
        cap=len(a)+2*len(h)-d['d']
        assert 0<=cap<len(h)
        y=0
        for r in range(L):
            p=[gate[tuple(sorted(u//L*L+(u+r)%L for u in v))] for v in h]
            assert len(p)==len(set(p))
            for block in combinations(p,cap+1):
                key=tuple(sorted(block))
                if key in seen:continue
                seen.add(key)
                if tag and not y:
                    y,=alloc(1);tags.append(y);order.append(hidx)
                f.append([-t for t in key]+([-y]if y else []))
    def select(o):return [q[modes.index(v)] for q,v in zip(choices,o,strict=True)]
    return f,select,tags,order

def test(n,k,rows,b,accepted,engine='cadical195',tag=False):
    t=monotonic()
    f,select,tags,order=build(n,k,rows,b,tag=tag)
    L=case(n,k)[3]
    if accepted:
        assert all(mismatch(q,L)==b for q in accepted)
    with Solver(name=engine,bootstrap_with=f)as s:
        for o in sorted(accepted):
            h=select(o)
            assert s.solve(assumptions=h+tags)
            s.add_clause([-t for t in h])
        assert not s.solve(assumptions=tags)
        print(n,k,'one hot',b,len(rows),len(f),len(accepted),engine,s.accum_stats()['conflicts'],round(monotonic()-t,2),flush=True)
        if tag:
            active=set(s.get_core())
            return [rows[j]for t,j in zip(tags,order)if t in active]

def compress():
    a=read(R/'unrestricted_22_33.json')['words']
    for j in range(12):
        q=test(PEAK,'X',a,33,best('X'),tag=True)
        if len(q)>=len(a):break
        a=q
    put(R/'exceptions.json',dict(words=a))
def complete_orbits():
    """Transport each verified full-length schedule through physical
    row/column isomorphisms. Include the reversed sector by duality.
    The images of *one* sector are counted, never their Cartesian product.
    """
    from strong_clock import images,convert,locations
    from strong_verify import transport
    found={k:set()for k in 'XZ'}
    for name,size in (('full22',2),('phase22',6)):
        spec=read(R/name/'design.json')
        base=read(R/'exact'/spec['source'])
        key=base['key']
        assert spec['refine']==base['period']==2 and base['d']==22
        assert spec['choice'][key]==convert(PEAK,key,2,base['choice'])
        a,b,v=locations(PEAK,key,2,base['choice'])
        orbit=set(images(PEAK,key,2,base['choice']))
        for k in 'XZ':
            assert sum(sig==k for sig,_ in orbit)==size
        for k,o in sorted(orbit):
            c,s,pairs=locations(PEAK,k,2,o)
            h=np.zeros((396,396),np.uint8)
            h[np.arange(396)[:,None],np.array(pairs)]=1
            transport(PEAK,base,k,np.arange(396),a,b,c,s,h,v)
            full=tuple(o[i*2+j%2]for i in range(9)for j in range(22))
            assert full not in found[k]
            found[k].add(full)
    for k in 'XZ':assert found[k]==best(k)
    print('PASS all 8 + 8 length-396 minimal exception patterns, two solved orbits',flush=True)

def lower378():
    from hybrid import NEXT
    from strong_clock import rotation
    dual(NEXT)
    design=read(DIR/NEXT/'refine/minimum21/design.json')
    assert design['refine']==7
    for k in 'XZ':
        modes=[tuple(sorted(permutation.index(t)for t in q))
               for permutation,q in zip(rotation(NEXT,k,7),design['choice'][k],strict=True)]
        assert len(modes)==63 and mismatch(modes,7)*3==18
    words=read(DIR/NEXT/'refine/exceptions.json')['words']
    assert len(words)==25
    for engine in ('cadical195','glucose42'):
        test(NEXT,'X',words,17,[],engine)
def verify():
    lower378()
    complete_orbits()
    dual()
    from strong_clock import rotation
    design=read(R/'full22/design.json')
    assert design['refine']==2
    for k in 'XZ':
        options=best(k)
        assert len(options)==8 and all(mismatch(w,22)==33 for w in options)
        a=[]
        for permutation,q in zip(rotation(PEAK,k,2),design['choice'][k],strict=True):
            a.append(tuple(sorted(permutation.index(z)for z in q)))
        actual=tuple(a[i*2+j%2]for i in range(9)for j in range(22))
        assert actual in options
        # Exhaust all parity-dependent orders. With no restriction
        # on the defect count, the same eight are the only candidates.
        if k=='X':
            from parity_optimum import restrict,known,P
            U=read(P)['words']
            weights(PEAK,'X',U)
            assert len(U)==87
            assert {tuple(w[i*2+j%2]for i in range(9)for j in range(22)) for w in known()}==options
            for engine in ('cadical195','glucose42'):
                assert restrict(U,engine,tight=False)==[]
    a=read(R/'exceptions.json')['words']
    assert len(a)==108
    for engine in ('cadical195','glucose42'):test(PEAK,'X',a,33,best('X'),engine)
if __name__=='__main__':
    if 'save'in sys.argv:compress()
    verify()
