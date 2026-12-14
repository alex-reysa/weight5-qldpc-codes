"""Move any subset of a cubic row's endpoints by one step.

The row and column totals of the marking must be constant along a
fibre, but may differ between fibres. For each logical of the parent
the XOR of the marked bits gives the exact new Hamming weight. Cuts
are valid for every admissible marking regardless of the current model.
"""
import sys,json,math,time
from codes import *
from shear import prepare,translate
from cubic_upper import support
from collections import Counter,defaultdict
from itertools import combinations,product
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
D=OUT/'search/fibre_moves'
PEAK='qc_400_8_19'
def source(name):
    if name.startswith('f'):
        from endpoint_learn import signs,make
        a,sg=name[1:].split(':')
        s,L,t=signs(a,int(sg))
        return (*make(s,L,t),L)
    elif name.startswith('d'):
        from endpoint_audit import substrate,make
        i,sg=map(int,name[1:].split(':'))
        s,L,t=substrate(i,sg)
        return (*make(s,L,t),L)
    d=read(OUT/'codes'/(name+'.json'))
    return (*construct(d['spec'])[:2],d['spec']['L'])
def update(x,z,M,L):
    n=len(x);A=x[:,:n]
    assert np.array_equal(z[:,n:],A.T)
    assert (M<=A).all()
    assert all(np.all(c.reshape(-1,L)==c[::L,None])for c in (M.sum(0),M.sum(1)))
    X=x.copy();Z=z.copy()
    X[:,:n]^=x[:,n:]@M%2
    Z[:,n:]^=z[:,:n]@M.T%2
    assert np.all(X.sum(1)==5) and np.all(Z.sum(1)==5)
    assert np.all(X.sum(0)+Z.sum(0)==5)
    return X,Z
def validate(C,S,n,k,h,w):
    assert len(h)==len(set(h)) and len(w)==len(set(w))
    assert all(0<=j<n for j in h+w)
    support(C,S,w+[n+j for j in h] if k=='X' else h+[n+j for j in w])
class Moves:
    def __init__(self,x,z,L,p,g,mode,engine='cadical195'):
        self.x,self.z,self.n,self.L,self.p,self.g=x,z,len(x),L,p,g
        self.idx,self.top=prepare(x,z,L,p)
        self.N=self.top
        self.bits={}
        self.s=Solver(name=engine)
        self.cls=0
        self.mode=mode
        self.saved=[]
        self.seen=set()
        self.bounds(mode)
    def var(self):
        self.top+=1
        return self.top
    def add(self,x):
        self.s.add_clause(x);self.cls+=1
    def equal(self,inputs,v,fn):
        for t in product((0,1),repeat=len(inputs)):
            self.add([(-i if b else i)for i,b in zip(inputs,t)]+[v if fn(sum(t)) else -v])
    def bounds(self,mode):
        for side,A in enumerate((self.idx,self.idx.T)):
            for i in range(0,self.n,self.L):
                # The three thresholds give the selected degree.
                th=[self.var()for _ in range(3)]
                if mode=='inner':self.add([th[0]]);self.add([-th[2]])
                elif mode=='perfect':self.add([th[0]]);self.add([-th[1]])
                else:assert mode=='all'
                for j in range(i,i+self.p):
                    vs=A[j][A[j]!=0].tolist()
                    assert len(vs)==3
                    for k in range(3):
                        for t in combinations(vs,k+1):self.add([th[k]]+[-q for q in t])
                        for t in combinations(vs,3-k):self.add([-th[k]]+list(t))
    def xor(self,v):
        if len(v)==1:return v[0]
        key=tuple(sorted(v))
        if key not in self.bits:
            w=self.var();self.equal(v,w,lambda a:a%2)
            self.bits[key]=w
        return self.bits[key]
    def threshold(self,items,r):
        if r<=0:return
        if r>len(items):self.add([]);return
        key=tuple(sorted(items)),r
        if key in self.seen:return
        self.seen.add(key)
        size=len(items)-r+1
        if math.comb(len(items),r-1)<=115:
            for t in combinations(items,size):self.add(list(t))
        else:
            formula=CardEnc.atleast(items,bound=r,top_id=self.top,encoding=EncType.seqcounter)
            self.top=max(formula.nv,self.top)
            self.s.append_formula(formula.clauses);self.cls+=len(formula.clauses)
    def learn(self,k,h,w):
        n,L=self.n,self.L
        C,S=(self.z,self.x) if k=='X' else (self.x,self.z)
        assert k in 'XZ'
        validate(C,S,n,k,h,w)
        self.saved.append([k,h,w])
        A=self.idx.T if k=='X' else self.idx
        M=A[:,h]
        r=np.flatnonzero(M.any(1)).tolist()
        for u in range(self.p):
            h2=translate(h,L,u);w2=set(translate(w,L,u))
            rr=translate(r,L,u)
            rhs=self.g-len(h)-len(w2.difference(rr))
            if rhs<=0:continue
            args=[]
            for row,j in zip(A[np.ix_(rr,h2)],rr):
                lit=self.xor(row[row>0].tolist())
                args.append(-lit if j in w2 else lit)
            self.threshold(args,rhs)
    def model(self,limit):
        self.s.conf_budget(limit)
        a=self.s.solve_limited()
        if not a:return a,None,None
        selected=[v for v in self.s.get_model() if 0<v<=self.N]
        bits=np.zeros(1+self.N,np.uint8)
        bits[selected]=1
        return True,selected,bits[self.idx]
    def close(self):self.s.delete()

def smallwords(name,limit=1000):
    # Transfer only independently checked logical supports.
    if name==PEAK:
        known=set()
        for f in sorted((OUT/'search/shear').glob(f'{name}_*_20*.jsonl')):
            for line in f.open():
                rec=json.loads(line)
                if 'chosen' not in rec:continue
                for k,h,w in rec.get('cuts',[]):
                    a=(k,tuple(sorted(h)),tuple(sorted(w)))
                    if a not in known:
                        yield k,h,w
                        known.add(a)
                        if len(known)==limit:return
def stem(name,p,g,mode):
    return D/f"{name.replace(':','_')}_{p}_{g}_{mode}.json"
def trial(name,p,g,mode='all',limit=50000,iterations=80,verbose=False,seed=True):
    x,z,L=source(name)
    n=len(x)
    t=time.monotonic()
    a=Moves(x,z,L,p,g,mode)
    if seed:
        for k,h,w in smallwords(name):a.learn(k,h,w)
    data=dict(name=name,g=g,period=p,mode=mode,limit=limit,iterations=iterations)
    best=0;sel=None
    for step in range(iterations):
        if verbose:print('search',step,len(a.saved),len(a.seen),a.cls,a.top,round(time.monotonic()-t,2),flush=True)
        flag,sel,M=a.model(limit)
        if not flag:
            end='unsat'if flag is False else 'budget';break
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
            if verbose:print('step',name,p,g,k,d,len(sel),flush=True)
            sel=None
            break
        else:
            end='candidate'
            print('QUALIFIES',name,p,g,mode,step,flush=True)
            break
    else:end='cap'
    a.close()
    data.update(status=end,model=sel,words=a.saved,best=best,clauses=a.cls)
    put(stem(name,p,g,mode),data)
    print('fibre moves',name,p,g,mode,end,len(a.saved),a.cls,best,round(time.monotonic()-t,2),flush=True)
    return data

def replay(name,p,g,mode,engine='cadical195'):
    x,z,L=source(name)
    r=read(stem(name,p,g,mode));assert (name,p,g,mode)==(r['name'],r['period'],r['g'],r['mode'])
    a=Moves(x,z,L,p,g,mode,engine)
    for k,h,w in r['words']:a.learn(k,h,w)
    assert a.cls==r['clauses']
    if r['status']=='unsat':assert a.s.solve()is False
    elif r['status']=='candidate':
        sel=r['model']
        assert a.s.solve(assumptions=[v if v in sel else -v for v in range(1,a.N+1)])
        j=np.zeros(a.N+1,np.uint8);j[sel]=1
        X,Z=update(x,z,j[a.idx],L)
        assert all(solve(X,Z,k)['exact_distance']>=g for k in 'XZ')
    else:assert r['status'] in ('budget','cap')
    a.close()
    print('replay',engine,name,p,g,mode,r['status'],a.cls,flush=True)
if __name__=='__main__':
    for p in sys.argv[1:]:
        if p=='replay':continue
        if 'replay'in sys.argv:replay(PEAK,int(p),20,'all')
        else:trial(PEAK,int(p),20,verbose=True)
