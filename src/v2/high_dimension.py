"""Final verification of the fixed k>=10 portion for simple cubic supports.
Rebuild the small independent-row classification from pinned genbg source.
"""
import subprocess,tempfile,shutil,os,sys,tarfile,io,json
import networkx as nx
from pathlib import Path
from collections import Counter
import numpy as np
from codes import OUT,ROOT,read,digest
import rank_shape,release,splice,fano_piece
from bases import info,kernel
from multi_finish import qforms
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
PINS='454d3b0e605d649d13478afb090daef4a152f15c4a337a391fe69fded7e683f2'
DATA=OUT/'search/shape';RAW=ROOT/'results/xiper_downloads/shape/out'
ANS={(10,12):336,(10,13):390,(10,14):420,(12,12):408}
def compile_local(d):
    arc=ROOT/'benchmarks/pynauty-2.8.8.1.tar.gz'
    assert digest(arc)==PINS
    with tarfile.open(arc)as tar:tar.extractall(d,filter='data')
    src=d/'pynauty-2.8.8.1/src/nauty2_8_8';assert src.is_dir()
    cc=shutil.which('clang')or shutil.which('gcc')
    with (d/'build.log').open('w')as out:
        for cmd in [['sh','configure'],['make','-j4','genbg','shortg']]:
            p=subprocess.run(cmd,cwd=src,stdout=out,stderr=out,env={**os.environ,'CC':cc})
            if p.returncode:raise RuntimeError((d/'build.log').read_text()[-1100:])
    subprocess.run([cc,'-O3','-march=native','-pthread',str(ROOT/'src/v2/rank_shape.c'),'-o',str(src/'filter')],check=True)
    return src
def replay_one(t):
    src,args,expected,reference=t
    r,s,distinct=args;a,b=str(r),str(s)
    with subprocess.Popen([str(src/'genbg'),'-czq' if distinct else '-cq','-d3:1','-D3:3',a,b],stdout=subprocess.PIPE)as p:
        y=subprocess.run([str(src/'filter'),a,b,str(distinct)],stdin=p.stdout,capture_output=True,check=True)
        p.stdout.close()
        assert p.wait()==0
    counts=list(map(int,y.stderr.split()))
    assert counts==expected,(args,counts,expected)
    # Canonicalize each set with the same executable, removing all
    # dependence on the host word size or on the choice of graph label.
    def canonical(data):
        p=subprocess.run([str(src/'shortg'),'-q'],input=data,capture_output=True,check=True)
        return sorted(p.stdout.splitlines())
    if reference:
        reduced=canonical(b''.join(line+b'\n' for line in reference))
        assert len(reduced)==len(reference) and reduced==canonical(y.stdout)
    else:assert not y.stdout
    return counts[-1]
def shape_replay():
    book={}
    for v in (RAW/'budget.txt').read_text().splitlines():
        numbers=list(map(int,v.split()));idx=tuple(numbers[:3])
        assert idx not in book
        book[idx]=(numbers,[])
    assert set(book)==set(rank_shape.cases())
    for v in (RAW/'hits.txt').read_bytes().splitlines():
        r,s,w,g=v.split()
        book[int(r),int(s),int(w)][1].append(g)
    # Only ranks that actually need exclusion for the high-k claim.
    with tempfile.TemporaryDirectory()as d:
        src=compile_local(Path(d));jobs=[]
        for idx,info in book.items():
            r,s,k=idx
            if 2*(s-r)>=10:jobs.append((src,idx,*info))
        with ThreadPoolExecutor(3) as pool:total=sum(pool.map(replay_one,jobs))
    print('high-k genbg',len(jobs),'rank cases,',sum(v[2][3]for v in jobs),'input graphs,',total,'completions',flush=True)
    return book
def fano():
    # A Fano plane with one deleted edge on each side of a switch.
    a=fano_piece.instance(13,[0]*7)
    two=splice.join(a,a,0,0,0)
    m=np.zeros((14,14),np.uint8)
    for i,j,t in two['edges']:m[i,j]=1
    assert info(m)[0]==10
    # For a quartet avoiding the cut edge, the six paired row sites
    # do not see a transposed bit at the new stitch. Verify masks on
    # the FULL projection. This is essential for the interval argument.
    forms=list(qforms(m));assert len(forms)==12
    assert all(len(u)==7 and len(set(g))==6 and all(i!=j for i,j in g) for g,u,w in forms)
    E,V,P,H,last,aut=fano_piece.piece()
    for X in (m,m.T):
        sites={tuple(j for j in range(14)if w>>j&1)for w in kernel(X) if w.bit_count()==4}
        assert len(sites)==6
        assert sum(all(i<7 for i in v)and 0 not in v for v in sites)==3
        assert sum(all(i>=7 for i in v)and 7 not in v for v in sites)==3
    # No automorphism pruning is needed. Generate all voltages modulo a
    # simultaneous sign reversal, in the verified unimodular basis.
    counts=[]
    for L in (13,14,15):
        T=fano_piece.table(L)
        u=np.argwhere(T>=L);u=u[u[:,0]<=L//2]
        events=[len(u)]
        for r in sorted(set(last)-{3}):
            if not len(u):break
            extra=r-u.shape[1];add=np.indices((L,)*extra).reshape(extra,-1).T
            F=H[np.array(last)==r,:,:r].reshape(-1,r)
            x=np.column_stack((np.repeat(u,len(add),0),np.tile(add,(len(u),1))))
            w=(x@F.T%L).reshape(len(x),-1,3)
            u=x[(T[tuple(w.transpose(2,0,1))]>=L).all(1)]
            events.append(len(u))
        assert len(u)==0
        counts.append(events)
    print('Fano restrictions 13,14,15',counts,flush=True)
    return nx.from_numpy_array(np.block([[np.zeros_like(m),m],[m.T,np.zeros_like(m)]]))
def verify():
    seen=set()
    for v in release.products():
        if v['k']<10:continue
        sp=release.compressed(v)
        assert v['n']==ANS[v['k'],v['d']] and v['weights']==v['degrees']=={'5':v['n']}
        assert all(len({i for i,t in w})==3 for w in sp['columns'])
        seen.add((v['k'],v['d']))
    assert seen==set(ANS)
    book=shape_replay();G=fano();count=0
    for s in range(10,18):
        for r in range((s+1)//2,s-4):
            k=2*(s-r)
            for L in range(12,210//s+1):
                # For fixed k, codes at larger k cannot be used to fill
                # in the lower envelope.
                goal=max([12]+[d+1 for (u,d),n in ANS.items() if u==k and n<=2*s*L])
                if goal>L:continue
                w=int(2+2*L//3<goal)
                available=[p for p in (0,1)if (r,s,p) in book and p<=w]
                assert available,(r,s,L,k,goal,w)
                y,gr=book[r,s,min(available)]
                if gr:
                    assert (s,r)==(14,9) and L==goal and len(gr)==1
                    assert nx.is_isomorphic(nx.from_graph6_bytes(gr[0]),G)
                    count+=1
    assert count==3
    print('PASS simple cubic products k>=10',ANS,flush=True)
if __name__=='__main__':
    if 'trial'in sys.argv:shape_replay();fano()
    else:verify()
