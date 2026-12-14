"""Degree-2/3 supports and cubic multigraphs. Search the true cycle space,
including loops contributed by coincident projected edges."""
from bases import *
from run_gauge import materialize
import cloud,watch,random,time,math,collections,base64,zlib,sys
from pathlib import Path
D=Path('results/v2/search')
def kernel_source():
    src=Path('src/v2/gauge.c').read_text()
    # A repeated projected edge cancels in the binary kernel. Its two
    # distinct lift endpoints remain in the vertical completion problem.
    i=src.index('   for(int i=0;i<nr1;i++)if(h[i]&a)')
    j=src.index('       int u=ed[b]',i)
    src=src[:i]+'''   for(int i=0;i<nr1;i++){
       int b=-1,c=-1;
       for(int j=0;j<ne;j++)if(ed[j][tr]==i && a>>ed[j][1-tr]&1){
           if(b<0)b=j;else if(c<0)c=j;else abort();
       }
       if(b<0)continue;
       if(c<0)abort();
       if(m>=PAIRS){nd=MAX;break;}
'''+src[j:]
    # Edges are sorted by endpoints, with parallel copies consecutive.
    src=src.replace('int dist=L;', '''int ok=1;
        for(int j=1;j<ne;j++)if(ed[j-1][0]==ed[j][0]&&ed[j-1][1]==ed[j][1]&&e[j]==e[j-1]){ok=0;break;}
        if(!ok)continue;
        int dist=L;''')
    src=src.replace('L>80','L>106').replace('counts[81]', 'counts[107]')
    return src
def cases():
    p=cloud.ROOT/'irregular/out';allrows={}
    for line in open(p/'budget.txt'):
        a,b,cap,n,u,m,q=map(int,line.split())
        assert cap==540 and (a,b) not in allrows
        allrows[a,b]=[n,u,m,q]
    expected=[]
    for l in open(D/'irregular/points'):
        t=list(map(int,l.split()));expected.extend(zip(t[::3],t[1::3]))
    assert set(expected)==set(allrows)
    print('nauty',len(allrows),np.sum(list(allrows.values()),0),flush=True)
    num=collections.Counter()
    for j,line in enumerate(open(p/'hits.txt')):
        a,b,k,kind,*values=map(int,line.split())
        m=np.array([[int(d>>t&1)+int(e>>t&1) for t in range(b)] for d,e in zip(values[::2],values[1::2])],np.uint8)
        assert m.shape==(a,b) and min(m.sum(0).min(),m.sum(1).min())>=2
        assert max(m.sum(0).max(),m.sum(1).max())<=3 and bool(kind)==bool(m.max()==2)
        assert info(m%2)[0]==k
        num[a,b]+=1
        yield j,m,k,kind
    assert all(num[k]==v[-1]for k,v in allrows.items())
def thin(m):
    # Optimistic integer caps only. A term of cycle rank h pays at most
    # h floor(L/2) by setting the tree displacements to zero. This is a
    # thinning rule, including for disconnected completion graphs.
    out=set()
    for u in [m,m.T]:
        for w in kernel(u%2):
            z=[i for i in range(u.shape[1]) if w>>i&1];t=u[:,z]
            v=np.flatnonzero(t.sum(1));assert (t.sum(1)[v]==2).all()
            nodes=set([0])
            while 1:
                new=nodes|set(np.flatnonzero(t[(t[:,list(nodes)]>0).any(1)].any(0)))
                if new==nodes:break
                nodes=new
            if len(nodes)!=len(z):continue
            h=len(v)-len(z)+1
            if h<=2:out.add((len(z),h,int(t.max())))
    return sorted(out)
def upper(L,items):
    cap=L
    for w,h,v in items:
        if w==2 and h==2 and v==1:cap=min(cap,2+2*L//3)
        else:cap=min(cap,w+h*(L//2))
    return cap
def job(j,m,k,kind,L,goal,budget,cap):
    edges,free=edge_ids(m)
    out=[];nvar=len(free)
    for t,(i,c) in enumerate(edges):
        out.append([i,c,1+free.index(t) if t in free else 0,0])
        if m[i,c]==2:
            nvar+=1;out.append([i,c,nvar,0])
    return dict(a=m.shape[0],b=m.shape[1],L=L,step=1,goal=goal,k=k,cap=cap,draws=budget,edges=out,nvar=nvar,
                label=('A5_multi' if kind else 'A6_irreg')+'_'+str(j))
def candidates():
    stats=Counter()
    for j,m,k,kind in cases():
        a,b=m.shape;p=a+b;stats['total',kind]+=1
        if max(m.sum(0))==2 or max(m.sum(1))==2:continue
        items=thin(m)
        ok=[];best=0.
        for L in range(max(12,(100+p-1)//p),min(420//p,63)+1):
            n=p*L;u=upper(L,items)
            if u<12:continue
            lim=6. if n<=300 else 7.33
            if u*u*k/n>lim:ok.append(L);best=max(best,u*u*k/n)
        if not ok:continue
        stats['seen',kind]+=1;stats['k',k]+=1
        yield j,m,k,kind,ok,best
    print(stats,flush=True)
def jobs():
    tasks=[]
    for j,m,k,kind,ok,best in candidates():
        a,b=m.shape
        for L in sorted({max(ok),max([i for i in ok if i*(a+b)<=300] or ok)}):
            n=L*(a+b)
            goal=max(12,1+math.isqrt(((600 if n<=300 else 733)*n)//(100*k)))
            if a+b<=12 or kind:budget=300000;cap=4
            elif a+b<=16:budget=80000;cap=3
            else:budget=12000;cap=2
            v=job(j,m,k,kind,L,goal,budget,cap)
            v['draws']=min(budget,max(250,(L**v['nvar'])//2))
            tasks.append(v)
    return tasks
def launch(tag,tasks):
    d=D/tag;d.mkdir(exist_ok=True);src=d/'gauge.c';src.write_text(kernel_source())
    random.Random(991233).shuffle(tasks)
    with open(d/'gauge.in','w') as fp:
        for i,v in enumerate(tasks):
            v['seed']=52231+7919*i
            print(i,v['a'],v['b'],v['L'],v['step'],v['goal'],v['cap'],len(v['edges']),v['nvar'],v['draws'],v['seed'],*(x for r in v['edges'] for x in r),file=fp)
    (d/'tasks.json').write_text(json.dumps(tasks))
    lines=(d/'gauge.in').read_bytes().splitlines(True);n=16
    while True:
        points=[base64.b64encode(zlib.compress(b''.join(lines[j::n]),9)) for j in range(n)]
        if max(map(len,points))<=3700:break
        n+=8
    print(len(tasks),len(points),sum(4*v['draws'] for v in tasks),flush=True)
    (d/'points').write_bytes(b'\n'.join(points)+b'\n')
    cloud.start(tag,[src,'src/v2/gauge_points.sh'],'sh /tmp/gauge_points.sh',d/'points',reduce=cloud.zipped(['hits.txt','budget.txt']),memory=2)
    watch.fetch(tag)
if __name__=='__main__':
    a=jobs();print(len(a),sum(4*v['draws'] for v in a))
    if 'submit' in sys.argv:launch('irregL',a)
