"""Independent replay of the finite search on the two parallel-edge projections.

The threshold is deliberately looser than the final global upper bound 22/3.
At (9,22) the elementary upper bound L already suffices. Replaying this extra
row after a second, uncapped run also checks how the new optimum was found.
"""
from audit_parallel import instance,SEARCH
from parallel_run import gen
from double_compile import layout,encode,six_catalog
from cubic_upper import check_cert,antipode
from collections import Counter
from codes import ROOT,read,put
import numpy as np,json,time,subprocess,tempfile,sys,shutil
from pathlib import Path
def assumptions(name):
    A,R,U,auto,last,G,masks=layout(name)
    n=len(A)
    assert last==sorted(last) and len(last)==6 and all(3<=j<=n for j in last)
    assert np.array_equal(A@R,np.eye(n))
    assert all(not u[:,r:].any() for u,r in zip(U,last))
    assert any(np.array_equal(b,-np.eye(n)) for b in auto)
    assert all(abs(round(np.linalg.det(b)))==1 for b in auto)
    graph,terms=six_catalog(name)
    for t in [U,auto]+[v for j,v in terms]:assert np.max(np.abs(t).sum(axis=-1))<48
    for t in [G]+list(map(np.array,graph)):
        assert np.abs(t).max()<=1 and t.shape in [(3,6),(4,9)]
        assert all(any(np.array_equal(w,e) for w in t.T) for e in np.eye(t.shape[0]))
    return encode(name)
def run(include22=True,save=False):
    start=time.monotonic()
    data={};rows=Counter();archive={}
    for tag in ['parallelA']+(['parallelB'] if include22 else []):
        p=SEARCH/(tag+'-exact.jsonl')
        for r in map(json.loads,open(p)):
            n,L,g,*h=r['input']['origin']
            if (n,L,g)==(10,22,22):
                if tag=='parallelA':continue
            elif tag=='parallelB':continue
            key=n,L,g,tuple(h)
            assert key not in data
            data[key]=r
        for a in read(SEARCH/tag/'summary.json'):
            if tuple(a[:3])==(10,22,22) and tag=='parallelA':continue
            archive[tuple(a[:3])]=a[3]
    report=[]
    with tempfile.TemporaryDirectory() as td:
        prog=Path(td)/'replay'
        subprocess.run([shutil.which('clang') or 'gcc','-std=c11','-D_POSIX_C_SOURCE=200809L','-O3','-march=native','-pthread',ROOT/'src/v2/parallel4.c','-o',prog],check=True)
        sources={key:assumptions(key) for key in ['a6_5','a9_28']}
        for name,L,g,t,s in gen():
            n=10 if name=='a9_28' else 7
            if n==10 and L==22 and not include22:continue
            antipode.check_walk(L)
            sub=subprocess.run([prog,str(L),str(g),'50000','0','1'],capture_output=True,input=sources[name],check=True)
            total=Counter();seen=set();kept=Counter();count=0;equality=0
            for line in sub.stderr.splitlines():
                a,b,c,th,calls,fours,canon,six,*hist=map(int,line.split())
                assert (a,b,c)==(n,L,g) and th not in seen and len(hist)==L-g+1 and max(hist)<=50000
                seen.add(th);total.update(final_level=calls,fours=fours,canonical=canon,six_checks=six,sixes=sum(hist),retained=sum(hist))
                for j,v in enumerate(hist):kept[th,g+j]=v
            assert seen==set(range(4))
            expect=archive[n,L,g].copy()
            assert total==expect,(n,L,g,total,expect)
            for line in sub.stdout.splitlines():
                a,b,c,th,up,*h=map(int,line.split())
                assert (a,b,c)==(n,L,g) and 0<=min(h)<=max(h)<L and (h[0]*L+h[1])%4==th and len(h)==n
                kept[th,up]-=1
                r=data.pop((n,L,g,tuple(h)));spec=instance(name,L,h)
                assert r['input']['spec']==spec and r['input']['bound']==up
                w=min(r['witnesses'],key=lambda v:v['d']);d=w['d'];assert len(w['support'])==d
                if n==10 and L==22:
                    # Every lift has d <= L. Some of these witnesses meet L.
                    assert d<=L
                    equality+=int(d==L)
                    gate=L+1
                else:gate=g
                check_cert((h,spec,gate),[h,w['sector'],w['support']]);count+=1
            assert not any(kept.values()) and count==total['sixes']
            rows.update(total)
            report.append(dict(projection=name,L=L,goal=g,counts=dict(total),reached_gate=equality))
            print(name,L,g,count,equality,round(time.monotonic()-start,2),flush=True)
    assert not data
    if include22:
        p=SEARCH/'cubic/parallel.json'
        if save:put(p,report)
        else:assert read(p)==report
    print('two projections',rows,flush=True)
    return report
if __name__=='__main__':run('trial' not in sys.argv,'save' in sys.argv)
