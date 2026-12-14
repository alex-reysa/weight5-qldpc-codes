"""Reconstruct submitted checks from the reproduction section of each ZIP.

Run with no arguments for the full bundle, or specify a single ZIP.
Only the standard library is needed. No research modules or saved matrices
are used as construction inputs.
"""
import hashlib
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile

BASE = Path(__file__).resolve().parents[2]/'results/qldpc_challenge_pr'


def groups(s):
    return [[tuple(map(int, v.split(','))) for v in g.split()] for g in s.split('|')]


def cycle(L, columns, words=None, residues=False):
    """Propagate marked endpoints in the two sectors independently."""
    m = len(columns)*L
    def step(a, t):
        return a//L*L + (a+t)%L
    x = [{m+i, m+step(i, -1)} for i in range(m)]
    z = [{i, step(i, 1)} for i in range(m)]
    moved = {}
    for j, labels in enumerate(columns):
        assert len(labels)==3
        for t in range(L):
            v = j*L+t
            for i, a in labels:
                assert 0<=i<len(columns) and 0<=a<L
                u = i*L+(t+a)%L
                mark = words is not None and int(words[j][t%len(words[j])])==i
                if mark:
                    assert v not in moved
                    moved[v]=u
                x[step(u,int(mark))].symmetric_difference_update([v])
                z[step(v,-int(mark))].symmetric_difference_update([m+u])
    if words is not None:
        assert sorted(moved.values())==list(range(m))
    if residues:
        def index(a):
            j,t = divmod(a,L)
            return j*L + (t%3)*(L//3) + t//3
        x,z = [[{index(v) for v in q[i]} for i in sorted(range(m),key=index)] for q in (x,z)]
    return x,z


def plane(text, blocks, L):
    first,second,cuts=blocks
    offsets=[json.loads(v) for v in (first,second)]
    checks={}
    labels=list(range(2*L*L))
    for sector in 'XZ':
        a,b=range(L-3),range(-3,L)
        if sector=='Z':
            a,b=b,a
            offsets=[[(3-u,3-v) for u,v in c] for c in reversed(offsets)]
        rows=[]
        for i in a:
            for j in b:
                q={s*L*L+(i+u)*L+(j+v) for s,p in enumerate(offsets) for u,v in p
                   if 0<=i+u<L and 0<=j+v<L}
                if q:
                    rows.append(q)
        checks[sector]=rows
    def delete(ids):
        for sector,rows in checks.items():
            checks[sector]=[q-ids for q in rows if q-ids]
        labels[:]=[i for i in labels if i not in ids]
    for cut in cuts.split():
        rows=checks[cut[0]]
        i=int(cut[1:])
        hit=[j for j,q in enumerate(rows) if i in q]
        assert len(hit) in (1,2)
        if len(hit)==2:
            rows[hit[1]] ^= rows[hit[0]]
        rows.pop(hit[0])
        delete({i})
    drop=re.search(r'zero-based positions ([\d, ]+) in',text)
    if drop:
        delete({labels[int(v)] for v in drop[1].split(',')})
    index={v:i for i,v in enumerate(labels)}
    xy=[list(divmod(v%(L*L),L)) for v in labels]
    return [[{index[v] for v in q} for q in checks[k]] for k in 'XZ'],xy


def reconstruct(note):
    text=note.split('## Reproduction\n\n')[1]
    sep=chr(96)
    blocks=text.split(sep)[1::2]
    xy=None
    if text.startswith('Use seven groups'):
        a,b=[list(map(int,row.split())) for row in blocks[0].split('|')]
        cols=[[(j,0),((j+1)%7,a[j]),((j+3)%7,b[j])] for j in range(7)]
        pair=cycle(18,cols,blocks[1].split(),True)
    else:
        L=int(re.search(r'L = (\d+)',text)[1])
        if text.startswith('Start from the open tile'):
            pair,xy=plane(text,blocks,L)
        elif 'columns of circulant blocks' in text:
            pair=[]
            for block in blocks:
                pair.append([{j*L + (r-e)%L for j,e in row} for row in groups(block)
                             for r in range(L)])
        elif 'exponent rows' in text:
            mat=re.search(r'exponent rows ([\d |]+)\.',text)[1]
            rows=[list(map(int,r.split())) for r in mat.split('|')]
            cols=[list(enumerate(q)) for q in zip(*rows,strict=True)]
            pair=cycle(L,cols,blocks[0].split(' | '))
        else:
            cols=groups(blocks[0])
            assert text.startswith(f'Use {len(cols)} by {len(cols)} blocks')
            pair=cycle(L,cols)
    return {k:[sorted(q) for q in a] for k,a in zip('XZ',pair,strict=True)},xy


def verify(path=None):
    if path is None:
        requests={r['slug']:r['sha256'] for r in json.loads((BASE/'manifest.json').read_text())}
        files=sorted((BASE/'packages').glob('*.zip'))
        assert {p.stem for p in files}==set(requests)
    else:
        files=[Path(path)]
    for p in files:
        with ZipFile(p) as archive:
            j=f'codes/{p.stem}.json'
            t=f'notes/{p.stem}.md'
            assert archive.namelist()==[j,t]
            checks,coords=reconstruct(archive.read(t).decode())
            raw=archive.read(j)
        if path is None:
            assert hashlib.sha256(raw).hexdigest()==requests[p.stem]
        doc=json.loads(raw)
        assert checks==doc['checks'],p.stem
        assert coords==doc.get('locality',{}).get('coordinates'),p.stem
        assert all(i<doc['n'] for side in checks.values() for q in side for i in q)
    print('PASS reproduction from ZIP notes alone',len(files),'proposals',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions are required')
    verify(*sys.argv[1:])
