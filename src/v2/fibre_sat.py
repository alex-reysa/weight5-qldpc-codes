"""A native-cardinality solver for all degrees and physical offsets."""
from fibre_quartets import *
class Native(Moves):
    def threshold(self,items,r):
        if r<=0:return
        if r>len(items):self.add([]);return
        cnt=Counter(items)
        for i in {abs(x)for x in items}:
            t=min(cnt[i],cnt[-i])
            cnt[i]-=t;cnt[-i]-=t;r-=t
        items=list(cnt.elements())
        if r<=0:return
        if r>len(items):self.add([]);return
        key=tuple(sorted(items)),r
        if key in self.seen:return
        self.seen.add(key)
        if not hasattr(self,'copies'):self.copies={}
        pos=Counter()
        for j,k in enumerate(items):
            pos[k]+=1
            if pos[k]==1:continue
            slot=abs(k),pos[k]
            if slot not in self.copies:
                w=self.var();self.copies[slot]=w
                self.add([-w,abs(k)]);self.add([w,-abs(k)])
            items[j]=self.copies[slot]*(1 if k>0 else -1)
        assert len({abs(v)for v in items})==len(items)
        if r==1:self.add(items)
        elif r==len(items):
            for j in items:self.add([j])
        else:
            self.s.add_atmost([-v for v in items],len(items)-r)
            self.cls+=1

def path(name,g,p,mode):
    return D/'sat'/f"{name.replace(':','_')}_{g}_{p}_{mode}.json"
def initial(name,g,bindings=True):
    seen=set()
    for k,h,w in sorted(quartets(name,g),key=lambda q:len(q[2])):
        q=k,tuple(h),tuple(w)
        if q not in seen:
            yield k,h,w
            seen.add(q)
    if name==PEAK:
        for k,h,w in library(name):
            q=k,tuple(h),tuple(w)
            if q not in seen:
                yield k,h,w
                seen.add(q)
    if bindings:
        for f in sorted((D/'sat').glob(f"{name.replace(':','_')}_{g}_*.json")):
            for k,h,w in read(f).get('learn',[]):
                q=k,tuple(h),tuple(w)
                if q not in seen:
                    yield k,h,w
                    seen.add(q)

def run(name=PEAK,g=20,p=2,mode='all',maxloss=1,engine='gc4',limit=60000,iters=300):
    t=time.monotonic()
    x,z,L=source(name)
    n=len(x)
    a=Native(x,z,L,p,g,mode,engine)
    for k,h,w in initial(name,g):
        if len(h)==4 and len(h)+len(w)>g+maxloss:continue
        a.learn(k,h,w)
    start=len(a.saved)
    print('initial',name,g,p,mode,a.cls,len(a.seen),len(a.saved),round(time.monotonic()-t,2),flush=True)
    data=dict(name=name,g=g,period=p,mode=mode,engine=engine,limit=limit,iterations=iters)
    best=0;sel=None
    for step in range(iters):
        flag,sel,M=a.model(limit)
        if not flag:
            status='unsat'if flag is False else 'budget'
            break
        X,Z=update(x,z,M,L)
        for k in ('XZ'if step%2==0 else 'ZX'):
            proof=solve(X,Z,k,timeout=450);d=proof['exact_distance']
            if d>=g:continue
            v=np.zeros(2*n,np.uint8);v[proof['witness']]=1
            if k=='X':h,w=v[n:],v[:n]^(M.T@v[n:]%2)
            else:h,w=v[:n],v[n:]^(M@v[:n]%2)
            a.learn(k,np.flatnonzero(h).tolist(),np.flatnonzero(w).tolist())
            assert not a.s.solve(assumptions=[v if v in sel else -v for v in range(1,a.N+1)])
            best=max(best,d)
            if step%20==0:print('iter',step,k,d,len(sel),a.cls,round(time.monotonic()-t,1),flush=True)
            sel=None
            break
        else:
            status='candidate'
            print('QUALIFIES',name,p,g,mode,step,flush=True)
            break
    else:status='cap'
    stats=a.s.accum_stats()
    a.close()
    data.update(status=status,model=sel,pre=a.saved[:start],learn=a.saved[start:],best=best,clauses=a.cls,stats=stats)
    put(path(name,g,p,mode),data)
    print('result',name,p,g,mode,status,len(data['learn']),a.cls,best,stats.get('conflicts'),round(time.monotonic()-t,2),flush=True)
    return data

def replay(file,engine='mc',sec=True):
    d=read(file)
    name,g,p,mode=[d[y]for y in ('name','g','period','mode')]
    x,z,L=source(name)
    a=Native(x,z,L,p,g,mode,engine)
    for w in d['pre']+d['learn']:a.learn(*w)
    assert a.cls==d['clauses']
    if sec and d['status']=='unsat':assert a.s.solve()is False
    if d['status']=='candidate':
        sel=d['model']
        assert a.s.solve(assumptions=[v if v in sel else -v for v in range(1,a.N+1)])
        bits=np.zeros(a.N+1,np.uint8);bits[sel]=1
        X,Z=update(x,z,bits[a.idx],L)
        assert all(solve(X,Z,k)['exact_distance']>=g for k in 'XZ')
    a.close()
    print('replayed',name,p,g,mode,d['status'],a.cls,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':
        for f in sorted((D/'sat').glob('*.json')):replay(f)
    else:
        for p in sys.argv[1:]:
            run(p=int(p))
