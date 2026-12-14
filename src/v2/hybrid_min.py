"""Compact witness covers for the minimum number of whole flagged row fibres.
A discarded pair may always be substituted by its two single-site errors.
An unrestricted omission lets each row choose its own cubic pair.
"""
from hybrid_select import violations,case,PEAK,NEXT,support,DIR,read,put
from itertools import combinations,product
import numpy as np
import sys

def options(name,key,unrestricted=False,nflags=2):
    doc,C,S,L,m,sets,Ms=case(name,key)
    assert m==9*L and len(Ms)==56
    choices=[]
    for f in combinations(range(m//L),nflags):
        if unrestricted:
            choices.extend(product(*[[-2] if i in f else sorted(k for k in sets[i*L] if k!=-1)for i in range(m//L)]))
        else:
            choices.extend([(-2 if i in f else j)for i,j in enumerate(M)]for M in Ms)
    return np.array(choices,np.int8)
def hit(a,labels,G,d):
    bill=np.full(len(G),len(a)+len(labels),int)
    for i,j in labels:bill+=(G[:,i]==-2 if j==-1 else G[:,i]!=j)
    return bill<d
def greedy(name,key,unrestricted=False,nflags=2):
    doc,C,S,L,m,sets,Ms=case(name,key)
    pool=violations(name,key)
    G=options(name,key,unrestricted,nflags)
    cols=[];allrows=[]
    for k,(a,h) in pool.items():
        q=hit(a,k,G,doc['d'])
        if q.any():cols.append(int.from_bytes(np.packbits(q,bitorder='little'),'little'));allrows.append([a,h])
    take=(1<<len(G))-1
    rows=[]
    while take:
        j=max(range(len(cols)),key=lambda i:(take&cols[i]).bit_count())
        if not take&cols[j]:break
        rows.append(allrows[j]);take&=~cols[j]
    print(name,key,'unrestricted'if unrestricted else 'matching',nflags,len(G),len(pool),len(rows),take.bit_count(),flush=True)
    if take:
        return G[np.unpackbits(np.frombuffer(take.to_bytes((len(G)+7)//8,'little'),np.uint8),bitorder='little')[:len(G)]==1]
    if 'save'in sys.argv:
        put(DIR/name/f'lower_{key}.json',dict(name=name,sector=key,nflags=nflags,unrestricted=unrestricted,rows=rows))
        verify(name,key)
def verify(name,key):
    doc,C,S,L,m,sets,Ms=case(name,key)
    v=read(DIR/name/f'lower_{key}.json')
    assert v['name']==name and v['sector']==key and v['nflags']==2
    assert v['unrestricted'] is True
    g=options(name,key,True)
    assert len(g)==78732
    terms={t:(i//L,j)for i,o in enumerate(sets)for j,t in o.items()}
    assert len(terms)==4*m
    removed=0
    for a,h in v['rows']:
        labels=[];w=set(a)
        assert len(w)==len(a)
        for e in h:
            labels.append(terms[tuple(e)])
            w.symmetric_difference_update(e)
        support(C,S,sorted(w))
        applies=hit(a,labels,g,doc['d'])
        assert applies.any()
        removed+=int(applies.sum())
        g=g[~applies]
    assert len(g)==0
    opt=read(DIR/name/'design.json')
    assert opt['choice'][key].count(-2)==3
    assert sum(s.count(-2)for s in opt['choice'].values())==6
    assert opt['period']*opt['capacity']==18*7+6*9==180
    print('PASS selective cover',name,key,removed,len(v['rows']),flush=True)
def allchecks():
    for name in (PEAK,NEXT):
        for key in 'XZ':verify(name,key)
if __name__=='__main__':
    if 'find'in sys.argv:
        for name in (PEAK,NEXT):
            for key in 'XZ':
                free=greedy(name,key,True)
                if free is not None:
                    print(free[:1])
                    assert greedy(name,key) is None
    else:allchecks()
