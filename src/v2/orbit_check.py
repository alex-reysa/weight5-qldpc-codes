"""Audit the stored multi-orbit projection library and the 834 A1/A2 inputs.

Check rank three ways (as stored, a binary circulant expansion, and polynomial
Smith factors). Verify both kinds of carry before any free shifts are chosen.
Only the original library and launch tapes are inputs. No search is run.
"""
from collections import Counter
from pathlib import Path
import json
import base64
import zlib

S=Path(__file__).resolve().parents[2]/'results/v2/search'


def minus_multiple(y,x,t):
    """Add t*x to y, using bits as coefficients in GF(2)[x]."""
    while t:
        if t&1:y^=x
        t>>=1
        x<<=1
    return y


def divide(a,b):
    assert b
    q=0
    while a.bit_length()>=b.bit_length():
        e=a.bit_length()-b.bit_length()
        q^=1<<e
        a^=b<<e
    return q,a


def gcd(a,b):
    while b:a,b=b,divide(a,b)[1]
    return a


def smith(A):
    """Euclidean row and column operations and a divisibility test at each pivot."""
    a=[v[:] for v in A]
    m=len(a)
    for k in range(m):
        I=range(k,m)
        while True:
            c=min(((a[i][j].bit_length(),i,j) for i in I for j in I if a[i][j]),default=None)
            if c is None:break
            _,i,j=c
            a[k],a[i]=a[i],a[k]
            for row in a:row[k],row[j]=row[j],row[k]
            u=a[k][k]
            for i in range(k+1,m):
                q=divide(a[i][k],u)[0]
                if q:a[i]=[minus_multiple(y,x,q) for x,y in zip(a[k],a[i])]
            if any(a[i][k] for i in range(k+1,m)):continue
            for j in range(k+1,m):
                q=divide(a[k][j],u)[0]
                if q:
                    for row in a:row[j]=minus_multiple(row[j],row[k],q)
            if any(a[k][k+1:]):continue
            # Move a nondivisible entry into this pivot row, reducing
            # the pivot degree on the next Euclidean reduction.
            obstruction=next((i for i in I for j in I if divide(a[i][j],u)[1]),None)
            if obstruction is None:break
            a[k]=[x^y for x,y in zip(a[k],a[obstruction])]
    assert all(not a[i][j] for i in range(m)for j in range(m) if i!=j)
    d=[a[i][i] for i in range(m)]
    assert all((not y) or (x and not divide(y,x)[1]) for x,y in zip(d,d[1:]))
    return d


def check_projection(v):
    g,s=v['g'],v['s']
    a=[[0]*s for _ in range(s)]
    binary=[0]*(g*s)
    for (i,j),delta in zip(v['edges'],v['delta'],strict=True):
        assert 0<=delta<g
        a[i][j]^=1<<delta
        for u in range(g):
            binary[i*g+(u+delta)%g]^=1<<(j*g+u)
    basis={}
    for x in binary:
        while x:
            j=x.bit_length()
            if j not in basis:
                basis[j]=x
                break
            x^=basis[j]
    d=smith(a)
    terms=[gcd(f,1+(1<<g)).bit_length()-1 for f in d]
    assert 2*sum(terms)==2*(s*g-len(basis))==v['k']


def verify():
    for g in (2,3,4):
        for a in (1,g):
            d=smith([[1,1,1],[1,2,1],[1,1,1<<a]])
            assert d==[1,3,1+(1<<a)]
            assert sum(gcd(f,1+(1<<g)).bit_length()-1 for f in d)==1+a
    library=json.loads((S/'multi.json').read_bytes())
    for v in library:check_projection(v)
    assert Counter(v['k']for v in library)=={6:2029,8:1617,10:102}
    tasks=json.loads((S/'multi/tasks.json').read_bytes())
    tape=(S/'multi/gauge.in').read_bytes().splitlines(keepends=True)
    parts=(S/'multi/points').read_bytes().splitlines()
    for k,b in enumerate(parts):
        assert zlib.decompress(base64.b64decode(b,validate=True))==b''.join(tape[k::len(parts)])
    used=set()
    counts=Counter()
    draws=Counter()
    for j,(task,line) in enumerate(zip(tasks,tape,strict=True)):
        model,s,g,index=task['label'].split('_')
        s,g,index=map(int,(s,g,index))
        v=library[index]
        used.add(index)
        assert (v['s'],v['g'],v['k'])==(s,g,task['k'])
        L=task['L']
        h=task['step']
        assert model in ('A1','A2') and h in (1,2) and L%h==0
        assert task['a']==task['b']==s*g and task['nvar']==len(v['v'])
        counts[model,h]+=1
        draws[model,h]+=4*task['draws']
        e=[]
        for t,((i,c),delta) in enumerate(zip(v['edges'],v['delta'],strict=True)):
            f=v['v'].index(t)+1 if t in v['v'] else 0
            for u in range(g):
                # x^delta acting on exponent g*z+u. In the direct
                # product, the orbit-index translation has no carry.
                z,w=divmod(u+delta,g)
                e.append([i*g+w,c*g+u,f,z if model=='A1'else 0])
        assert task['edges']==e
        assert list(map(int,line.split()))==[j,g*s,g*s,L,h,task['goal'],task['cap'],
             len(e),len(v['v']),task['draws'],task['seed'],*(x for u in e for x in u)]
    assert len(used)==89 and len(tasks)==834
    assert counts=={(m,h):c for m in ('A1','A2') for h,c in [(1,250),(2,167)]}
    assert draws=={(m,h):w for m in ('A1','A2')for h,w in [(1,120960000),(2,87000000)]}
    print('PASS multi-orbit Smith factors',len(library),'projections,',len(tasks),'verified task inputs',flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    verify()
