"""Small parity components of a subcubic product containing double edges."""
from low_replay import *
from codes import put,read
from functools import lru_cache
from collections import Counter,defaultdict
from math import isqrt
D=OUT/'search/leaf';D.mkdir(exist_ok=True)
@lru_cache(None)
def gates(r,p,isolated=False):
    k=p-2*r
    if k<=0:return []
    rr=[]
    for L in range(12,420//p+1):
        if L*p<100:continue
        g=lowdegree.gate(0,p,k,L)
        if g<=(1+L//2 if isolated else L):rr.append((L,g))
    return rr
def totals(iso):
    # A nontrivial component of rank r with a degree-one vertex
    # spans at most (2r+1)+(2r-1) vertices. An isolated vertex of M
    # uses a separate leaf partner, except the single double at p=2.
    # In particular p <= 8r is a conservative inequality in this case.
    for p in range(2,36):
        for r in range((p+1)//2):
            if p>(8 if iso else 4)*r and not(iso and p==2):continue
            if gates(r,p,iso):yield r,p
def shapes_leaf():
    ans=set()
    for R,P in totals(False):
        for r in range(1,R+1):
            for p in range(2*r,4*r+1):
                if not 2*(R-r)<=P-p<=4*(R-r):continue
                for a in range(max(r,p-2*r-1),p//2+1):
                    ans.add((r,a,p-a))
    for a in [(1,1,1),(1,1,2),(1,1,3)]:ans.add(a)
    return sorted(ans)
def build(src):
    # Reuse the complete row-basis recursion. Retain every completion
    # with an available leaf, including those with no projected kernel.
    text=(ROOT/'src/v2/lowdegree.c').read_text()
    h=text.index('    if(!low)return;')
    j=text.index('    int h=0;char',h)
    k=text.index('    for(int t=1;t<=22;t++)')
    l=text.index('    char line[142];',k)
    text=(text[:h]+'''    if(!low)return;
    irregular++;
'''+text[j:k]+text[l:]).replace('k>0&&p<=30','k>=0&&p<=30').replace('])<3;','])==1;')
    assert 'low|=wt(rows[i])==1' in text and 'low|=wt(cols[j])==1' in text
    path=src/'leaf.c';path.write_text(text)
    subprocess.run([shutil.which('clang')or'gcc','-O3','-march=native','-pthread',path,'-o',src/'low'],check=True)
def basis(save=False):
    assert set(totals(True))=={(0,2),*((1,p)for p in range(3,9))}
    cases=shapes_leaf();print('shapes',len(cases),flush=True)
    report=[]
    with tempfile.TemporaryDirectory()as d:
        src=compile_local(Path(d));build(src)
        for case in cases:
            counts,raw=scan(src,case)
            assert counts[-1]==len(raw.splitlines())
            gg=normal(src,raw)
            report.append([list(case),counts[3:],[g.decode()for g in gg]])
            if gg:print(case,counts[-1],len(gg),flush=True)
    print('total',sum(len(x[2]) for x in report),flush=True)
    if save:put(D/'basis.json',report)
    else:assert read(D/'basis.json')==report
    return report
if __name__=='__main__':basis('save'in __import__('sys').argv)
