"""Lazy separation for unrestricted physical hook orders.
Words are logical supports from the same experiment as the parity proof.
The verifier needs only the final short list, never this search.
"""
from parity_optimum import *
from scipy.sparse import csr_matrix
from time import monotonic
from functools import lru_cache
from pysat.card import CardEnc,EncType
from pysat.solvers import Solver
from itertools import combinations,product

def matrix(n,k,rows):
    d,C,S,L,m,sets,Ms=case(n,k)
    pairs,modes,terms,ins,slots=layout(n,k)
    loc={v:10*u+j for (u,j),v in ins.items()}
    tags=[];pos=[];rhs=[]
    for j,(s,h)in enumerate(rows):
        r=len(s)+2*len(h)-d['d']
        assert r>=0
        tags.extend([j]*len(h));pos.extend([loc[tuple(v)] for v in h])
        rhs.append(r)
    return csr_matrix((np.ones(len(pos),np.int16),(tags,pos)),shape=(len(rows),10*m)),np.array(rhs,np.int16)
def trials(n,k,rows,p,lim=40,blockings=(),ensure=False,maxdev=None,force=None):
    d,C,S,L,m,sets,Ms=case(n,k)
    start=monotonic();mat,rhs=matrix(n,k,rows);t0=monotonic()
    setup=len(rows);selected=[]
    hist={}
    with Solver(name='cadical195',bootstrap_with=formula(n,k,p,[],0)[0])as so:
        for clause in blockings:so.add_clause(clause)
        if maxdev is not None:
            # In each fibre mark one of 15 modes as common and charge
            # for every actual occurrence that does not use that mode.
            top=99*p;marks=[]
            for a in range(9):
                opts=list(range(top+1,top+16));top+=15
                so.add_clause(opts)
                for t in range(p):
                    top+=1;marks.append(top)
                    for opt,choice in zip(opts,layout(n,k)[1]):
                        for j in choice:so.add_clause([top,-opt,11*(a*p+t)+1+j])
            so.append_formula(CardEnc.atmost(marks,bound=maxdev,top_id=top,encoding=EncType.seqcounter).clauses)
        for step in range(lim):
            so.conf_budget(150000)
            z=so.solve_limited()
            if not z:
                print('end',n,p,z,step,len(selected),so.accum_stats()['conflicts'],round(monotonic()-start,1),flush=True)
                return z,selected
            V=set(so.get_model())
            opt=[tuple(u for u in range(10)if 1+i*11+u in V) for i in range(p*9)]
            assert all(len(w)==2 for w in opt)
            X=np.zeros((9*p,10),np.int16);X[np.arange(9*p)[:,None],np.array(opt)]=1
            Q=X.reshape((9,p,10))[:,np.add.outer(np.arange(L),np.arange(p))%p,:].transpose((0,1,3,2)).reshape(10*m,p)
            diff=(mat@Q).max(axis=1)-rhs
            sel=np.flatnonzero(diff>0)
            if not sel.size:
                dev=sum(p-max(Counter(opt[i*p:(i+1)*p]).values())for i in range(9))
                print('residual',n,p,step,'deviations',dev,'bank',len(selected),round(monotonic()-start,1),flush=True)
                for i in range(9):
                    a=opt[i*p:(i+1)*p]
                    print(i,Counter(a),''.join(str(next(u for u in h if u!=9))if 9 in h else '*'for h in a),flush=True)
                return opt,selected
            # Use the strongest constraints, favoring short clauses.
            if step<5 or step%50==0:print('step',step,len(sel),int(diff.max()),len(selected),round(monotonic()-start,2),flush=True)
            items=sorted(sel,key=lambda i:(-diff[i],rhs[i],i))[:50]
            assert all(i not in hist for i in items)
            hist.update(dict.fromkeys(items,1))
            extra=[rows[i]for i in items];selected.extend(extra)
            so.append_formula(formula(n,k,p,extra,0)[0])
    return None,selected

def universal(n,p,deviations=None):
    k='X';ex=[]
    if n==PEAK and p%2==0:
        for o in known():
            ex.append(block([o[i*2+j%2]for i in range(9)for j in range(p)]))
    if n==PEAK:a=simplify(n,k,allwords(n,k))
    else:
        def bank():
            for key in 'XZ':
                samples=list(seed(n,key))
                for flip,g in permute(n):
                    if flip!=(key!=k):continue
                    for a,h in samples:yield move(k,n,a,h,g)
            yield from read(DIR/n/f'project_21_X_6.json')
        a=simplify(n,k,bank())
    print('words',n,p,len(a),flush=True)
    res,rows=trials(n,k,a,p,lim=160,blockings=ex,maxdev=deviations)
    f=DIR/n/'refine'/f'unrestricted_{p}_{deviations}.json'
    put(f,dict(period=p,dev=deviations,result=res,words=rows))
if __name__=='__main__':
    n=PEAK if sys.argv[1]=='396'else NEXT
    universal(n,int(sys.argv[2]),int(sys.argv[3])if len(sys.argv)>3 else None)
