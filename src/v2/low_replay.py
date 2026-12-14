"""Replay the simple irregular support sieve from the pinned nauty source.

A row encountering a fresh column is independent of the rows so far.
Expanding a connected set until it covers all columns, then extending
to a basis, gives a connected rank-r submatrix with b <= 2*r+1.
Every row absent from that basis is some nonzero word of its span.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import tempfile,shutil,subprocess
import networkx as nx
import numpy as np
import lowdegree
from codes import ROOT,OUT,gf2_rank
from high_dimension import compile_local
from bases import kernel

RAW=ROOT/'results/xiper_downloads/lowdegree/out'
def shapes():
    # Equivalent direct enumeration of the integer inequalities, including
    # the floor of the score cutoff and non-empty rows and columns.
    sizes={}
    for n in range(100,421):
        for L in range(12,1+n//2):
            if n%L:continue
            p=n//L
            for a in range(1,p//2+1):
                b=p-a
                for r in range(1,a+1):
                    k=p-2*r
                    if k<=0 or b>2*r+1 or 3*k*L**2<=(18 if n<=300 else 22)*n:continue
                    sizes.setdefault((r,a,b),[]).append(L)
    assert set(sizes)==set(lowdegree.cases())
    assert len(sizes)==101 and all(r<=7 and b<=15 and b-r<=8 and a+b<=30 for r,a,b in sizes)
    return sizes
def scan(src,case):
    r,a,b=map(str,case)
    with subprocess.Popen([src/'genbg','-cq','-d1:1','-D3:3',r,b],stdout=subprocess.PIPE)as p:
        q=subprocess.run([src/'low',r,a,b],stdin=p.stdout,capture_output=True,check=True)
        p.stdout.close();assert p.wait()==0
    return list(map(int,q.stderr.split())),q.stdout

def normal(src,raw):
    if not raw:return []
    v=subprocess.run([src/'shortg','-q'],input=raw,capture_output=True,check=True)
    return sorted(v.stdout.splitlines())

def rebuild(src,book):
    cc=shutil.which('clang')or shutil.which('gcc')
    subprocess.run([cc,'-O3','-march=native','-pthread',ROOT/'src/v2/lowdegree.c','-o',src/'low'],check=True)
    def one(entry):
        case,(record,data)=entry
        counts,raw=scan(src,case)
        assert record==counts and len(raw.splitlines())==record[-1],(case,record,counts)
        assert len(data)==0 if not raw else data
        data2=normal(src,b''.join(g+b'\n'for g in data))
        assert data2==normal(src,raw) and len(data2)==len(data)
        return len(data)
    with ThreadPoolExecutor(3)as pool:
        return sum(pool.map(one,book.items()))

def load():
    cases=shapes();book={}
    for line in (RAW/'budget.txt').read_text().splitlines():
        z=list(map(int,line.split()));i=tuple(z[:3])
        assert len(z)==8 and i not in book
        book[i]=(z,[])
    assert set(book)==set(cases)
    for line in (RAW/'hits.txt').read_bytes().splitlines():
        r,a,b,g=line.split()
        book[int(r),int(a),int(b)][1].append(g)
    return book

def matrix(raw,case):
    r,a,b=case;G=nx.from_graph6_bytes(raw)
    assert nx.is_connected(G) and nx.is_bipartite(G)
    left,right=sorted(nx.bipartite.sets(G),key=len)
    assert (len(left),len(right))==(a,b)
    M=nx.to_numpy_array(G,nodelist=sorted(left)+sorted(right),dtype=np.uint8)[:a,a:]
    assert gf2_rank(M)==r and max(dict(G.degree()).values())<=3 and min(dict(G.degree()).values())<3
    return M
def limits(m):
    # Find the shortest projected certificate of each type.
    tree=cycle=1000;twin=False
    for a in (m,m.T):
        for w in kernel(a):
            q=[i for i in range(a.shape[1])if w>>i&1]
            z=a[:,q];v=z.sum(axis=1)
            assert all(k in (0,2)for k in v)
            if not nx.is_connected(nx.from_numpy_array(z.T@z)):continue
            h=np.count_nonzero(v)-len(q)+1
            if h==0:tree=min(tree,len(q))
            if h==1:cycle=min(cycle,len(q))
            if h==2 and len(q)==2:twin=True
    return tree,cycle,twin
def survivors(book):
    sizes=shapes()
    for key,(_,graphs) in sorted(book.items()):
        r,a,b=key
        for raw in graphs:
            m=matrix(raw,key);t,c,f=limits(m);k=a+b-2*r
            ls=[(L,lowdegree.gate(a,b,k,L))for L in sizes[key]
                if min(L,t,c+L//2,2+2*L//3 if f else L)>=lowdegree.gate(a,b,k,L)]
            assert ls
            yield raw.decode(),m,ls
def verify():
    book=load()
    with tempfile.TemporaryDirectory()as d:
        cnt=rebuild(compile_local(Path(d)),book)
    tot=[sum(u[0][j]for u in book.values())for j in range(3,8)]
    items=list(survivors(book))
    print('irregular simple',len(book),'rank cases, raw counts',tot,'survivors',cnt,flush=True)
    assert len(items)==cnt
    return items
if __name__=='__main__':
    for g,m,ls in verify():print(m.shape,g,len(ls),ls[0],ls[-1])
