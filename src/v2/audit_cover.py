"""Regenerate the field spaces, verify lifts, quotient by global field scalings."""
from cover_lifts import plan,cycles
from codes import *
from collections import Counter,defaultdict
from math import gcd
import fast,time
BASE=ROOT/'results/xiper_downloads'
def audit(tag='coverL'):
    d=OUT/'search'/tag;d.mkdir(exist_ok=True);t0=time.monotonic()
    src=BASE/tag/'out';hits=defaultdict(list);bgt=defaultdict(dict)
    for l in open(src/'hits.txt'):
        i,h,idx,s,*v=map(int,l.split())
        assert idx%4==h;hits[i].append((idx,s,v))
    for l in open(src/'budget.txt'):
        i,h,a,b,c,e=map(int,l.split())
        assert 0<=h<4 and h not in bgt[i] and 0<=e<=c<=b<=a
        bgt[i][h]=(a,b,c,e)
    cats=defaultdict(Counter);seen=set();count=0
    with open(BASE/'cover5a/out/hits.txt') as stream,open(d/'hits.jsonl','w') as out:
        for i,w,b,o,h,cap in plan(stream,0,1):
            assert i not in seen;seen.add(i)
            p=w['L'];q=w['nv'];m=w['cols'];size=p**q;assert i%100==p and gcd(h,size)==1
            mx=w['mx'];mz=w['mz'];excess=m-mx-mz
            cls=cats[excess]
            rows=hits.get(i,[]);car=Counter(idx%4 for idx,t,v in rows)
            for j in range(4):
                a,c,f,k=bgt[i][j];assert a==(b+3-j)//4 and k==min(f,cap)==car[j]
                cls.update(draws=a,connected=c,no4=f,saved=k)
            cls['spaces']+=1
            if not rows:continue
            forms=cycles(w);unique=set()
            for idx,score,v in sorted(rows,key=lambda a:(a[1],a[0])):
                f=lambda vec:sum(x*y for x,y in zip(v,vec))%p
                assert 0<=idx<b and (o+h*idx)%size==sum(t*p**j for j,t in enumerate(v))
                assert gcd(p,*v)==1 and len(v)==q and all(f(F) for F in w['bad'])
                assert score==sum(t for F,t in forms.items() if not f(F))
                u=pow(next(z for z in v if z),-1,p)
                vp=tuple(t*u%p for t in v)
                if vp in unique:continue
                unique.add(vp)
                E={(r,c):f(g) for r,c,*g in w['edges']}
                assert all((E[x,a]-E[y+mx,a]-E[x,c]+E[y+mx,c])%p==0 for x,y,a,c in w['pairs'])
                spec=dict(family='masked',L=p,cols=m,mx=mx,mz=mz,ex=[[r,c,t] for (r,c),t in E.items() if r<mx],ez=[[r-mx,c,t] for (r,c),t in E.items() if r>=mx])
                x,z,_=construct(spec);n=x.shape[1];k=n-fast.rank(x)-fast.rank(z)
                cls['distinct']+=1
                if not k:cls['k0']+=1;continue
                assert k>=excess*p and n<=420
                assert (x.sum(1)==5).all() and (z.sum(1)==5).all() and (x.sum(0)+z.sum(0)<=5).all()
                # Pair equations, nonzero forbidden forms and gauge gcd give
                # commutation, no same-sector four-cycles and connectivity.
                record=dict(label=f'cover{excess}',spec=spec,n=n,k=k,score=score,origin=[i,idx],voltage=v)
                print(json.dumps(record,separators=(',',':')),file=out)
                count+=1;cls['exact_queue']+=1
            if len(seen)%2000==0:print(len(seen),count,round(time.monotonic()-t0,2),flush=True)
    assert seen==set(bgt) and set(hits)<=seen
    put(d/'stats.json',dict(cats));print(cats,count,time.monotonic()-t0)
if __name__=='__main__':audit()
