"""Read the typeset generator tables, independently of the search software.

Usage: python src/v2/read_tables.py 396 6 22 > matrix.json
The solver input has no hints. Only NumPy and the LaTeX sources are needed.
With no arguments, compare every printed construction with its released checks.
"""
from pathlib import Path
import json
import re
import string
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT/'paper'
ABC = string.digits + string.ascii_lowercase + string.ascii_uppercase


def rows(table):
    for line in (PAPER/'generated'/f'{table}.tex').read_text().splitlines():
        if line.startswith(r'\addlinespace') or line==r'\midrule':
            continue
        assert line.endswith(r'\\')
        data = re.sub(r'\\texttt\{([^{}]+)\}',r'\1',line[:-2])
        yield [x.strip() for x in data.split('&')]


def shifts(L, h, w, labels):
    m = np.zeros((h*L,w*L),dtype=np.uint8)
    t = np.arange(L)
    for i,j,a in labels:
        assert 0<=i<h and 0<=j<w and 0<=a<L
        m[L*i+(t+a)%L,L*j+t] ^= 1
    return m


def product(A,L,marks=None):
    m = len(A)
    idx = np.arange(m)
    B = np.eye(m,dtype=np.uint8)
    B[(idx//L)*L+(idx+1)%L,idx] ^= 1
    X,Z = np.hstack((A,B)),np.hstack((B.T,A.T))
    if marks is not None:
        # M maps a horizontal input column to its single marked row.
        M = np.zeros_like(A)
        for col in idx:
            j,t = divmod(col,L)
            row = int(marks[j][t%len(marks[j])])
            k, = np.flatnonzero(A[row*L:(row+1)*L,col])
            M[row*L+k,col] = 1
        assert (M.sum(0)==1).all() and (M.sum(1)==1).all()
        X[:,:m] ^= B@M%2
        Z[:,m:] ^= B.T@M.T%2
    return X,Z


def fano():
    tex = (PAPER/'generators.tex').read_text()
    arrays = {}
    for k in 'abm':
        line, = [t.strip() for t in tex.splitlines() if t.strip().startswith(k+'_j&')]
        arrays[k] = line.rstrip('\\').split('&')[1:]
        assert len(arrays[k])==7
    labels = []
    for j in range(7):
        labels.extend([(j,j,0),((j+1)%7,j,int(arrays['a'][j])),
                       ((j+3)%7,j,int(arrays['b'][j]))])
    x,z = product(shifts(18,7,7,labels),18,arrays['m'])
    # The public checks order each 18-cycle by residue, then quotient.
    order = np.arange(126).reshape(7,6,3).transpose(0,2,1).ravel()
    return tuple(a[order][:,np.r_[order,126+order]] for a in (x,z))


def tables():
    pat = {}
    for key,s,letters in rows('supports'):
        pat[key] = letters.split()
        assert len(pat[key])==int(s)
    for n,k,d,q,L,key,expo in rows('shifts'):
        n,k,d,L = map(int,[n,k,d,L])
        assert q==f'{k*d*d/n:.3f}'
        labels = []
        for j,(p,e) in enumerate(zip(pat[key],expo.split(),strict=True)):
            assert len(p)==len(e)==3
            labels.extend((ord(c)-65,j,ABC.index(v)) for c,v in zip(p,e))
        s = len(pat[key])
        yield (n,k,d), product(shifts(L,s,s,labels),L)
    for n,k,d,L,b,tokens in rows('masks'):
        if b=='$H_X$':
            triple = tuple(map(int,[n,k,d]))
            size = int(L)
        block = tokens.split()
        m = shifts(size,len(block),len(block[0]),
                   [(i,j,ABC.index(t)) for i,a in enumerate(block)
                    for j,t in enumerate(a) if t!='.'])
        if b=='$H_X$':
            x = m
        else:
            assert b=='$H_Z$' and not any([n,k,d,L])
            yield triple,(x,m)
    changes = list(rows('changes'))
    n,d,L = map(int,changes[0][:3])
    a,b,c,e = map(int,changes[0][3].split())
    assert [r[4] for r in changes]==['0','1','2']
    labels = [(j//3,j%3,t) for j,t in enumerate([0,0,0,0,a,b,0,c,e])]
    yield (n,4,d),product(shifts(L,3,3,labels),L,[r[5] for r in changes])
    yield (252,6,16),fano()


def sparse(m):
    return [np.flatnonzero(r).tolist() for r in m]


def instance(key):
    for triple,(x,z) in tables():
        if triple==key:
            return dict(schema='cssdist.code.v1',name='input',n=key[0],hx=sparse(x),hz=sparse(z))
    raise ValueError('Parameter triple absent from the printed tables')


def verify():
    dest = ROOT/'results/qldpc_challenge_pr'
    offered = {v['slug'] for v in json.loads((dest/'manifest.json').read_text())
               if v['track']=='weight5'}
    seen = set()
    for triple,(x,z) in tables():
        slug = '-'.join(map(str,triple))
        assert slug not in seen and x.shape[1]==z.shape[1]==triple[0]
        seen.add(slug)
        a = np.vstack((x,z))
        assert np.all(a.sum(1)==5) and np.all(a.sum(0)==5)
        assert not (x@z.T%2).any()
        if slug in offered:
            data = json.loads((dest/'codes'/f'{slug}.json').read_bytes())['checks']
            assert data=={'X':sparse(x),'Z':sparse(z)},slug
        else:
            name = 'qc_'+slug.replace('-','_')
            doc = json.loads((ROOT/'results/v2/codes'/f'{name}.json').read_text())
            assert (doc['hx'],doc['hz'])==(sparse(x),sparse(z)),slug
    assert seen==offered|{'252-6-15','280-6-16'}
    print('PASS reconstruction solely from paper tables',len(seen),'including',
          len(offered),'exact matches to challenge check arrays',flush=True)


if __name__=='__main__':
    if len(sys.argv)==1:
        verify()
    elif len(sys.argv)==4:
        print(json.dumps(instance(tuple(map(int,sys.argv[1:]))),separators=(',',':')))
    else:
        raise SystemExit(__doc__)
