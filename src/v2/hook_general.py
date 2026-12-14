"""Obstructions to arbitrary translation-invariant weight-5 pair orders."""
from hybrid_select import *
from itertools import combinations as comb
from collections import defaultdict
from functools import lru_cache

@lru_cache(None)
def layout(name,key):
    doc,C,S,L,m,sets,Ms=case(name,key)
    pairs=list(comb(range(5),2))
    modes=[(i,j)for i,j in comb(range(10),2)if not set(pairs[i])&set(pairs[j])]
    assert len(modes)==15
    terms={};ins={}
    slots=[]
    for u in range(m):
        i=u//L;t=u%L
        row=[int(w)for w in np.flatnonzero(S[i*L])]
        row=[v//L*L+(v+t)%L for v in row]
        assert len(row)==5 and sorted(row)==np.flatnonzero(S[u]).tolist()
        slots.append(row)
        for j,(a,b) in enumerate(pairs):
            e=tuple(sorted((row[a],row[b])))
            assert e not in terms
            terms[e]=(i,j)
            ins[u,j]=e
    return pairs,modes,terms,ins,slots
def incidence(name,key):
    doc,C,S,L,m,sets,Ms=case(name,key)
    pairs,modes,terms,ins,slots=layout(name,key)
    d=doc['d']
    records=completion(name,key)
    words=defaultdict(list)
    for w in records:words[len(w)].append(w)
    forbid=set()
    for r in words[d]:
        for p in comb(r,2):
            if p in terms:forbid.add(terms[p])
    print(name,key,Counter(map(len,records)),len(forbid))
    for i in range(9):
        allowed=[(a,b) for a,b in modes if (i,a)not in forbid and (i,b)not in forbid]
        print(i,'forbid',[str(a)+str(b)for j,(a,b)in enumerate(pairs)if(i,j)in forbid],len(allowed),'be',sum(3 in v or 9 in v for v in allowed))
if __name__=='__main__':
    for n in PEAK,NEXT:incidence(n,'X')
def record(name,key):
    doc,C,S,L,m,sets,Ms=case(name,key)
    pairs,modes,terms,ins,slots=layout(name,key)
    d=doc['d']
    bounds={}
    def note(a,h):
        coeff=Counter(terms[tuple(p)]for p in h)
        rhs=len(a)+2*len(h)-d
        assert 0<=rhs<len(h)
        termsid=tuple(sorted((i,j,u)for (i,j),u in coeff.items()))
        if termsid not in bounds or bounds[termsid][0]>rhs:
            bounds[termsid]=(rhs,a,h)
    for a,h in violations(name,key).values():note(a,h)
    for w in completion(name,key):
        if len(w)>d+2:continue
        k=len(w)-d+1
        edges=[p for p in comb(w,2)if p in terms]
        for h in comb(edges,k):
            touched={u for p in h for u in p}
            if len(touched)==2*k:note(sorted(set(w)-touched),h)
    return [(ts,*v)for ts,v in bounds.items()]

def vars_for(terms,rhs,modes,flags=True):
    occ=defaultdict(dict)
    for i,j,value in terms:occ[i][j]=value
    return {i:[sum(occ[i].get(j,0)for j in mode)for mode in modes]+([0]if flags else [])for i in occ}

def compiled(name,key,rows):
    doc,C,S,L,m,sets,Ms=case(name,key);pairs,modes,*_=layout(name,key)
    costs=np.zeros((9,16,len(rows)),np.int8)
    rhs=np.empty(len(rows),np.int8)
    for index,(ts,b,a,h) in enumerate(rows):
        rhs[index]=b
        for i,v in vars_for(ts,b,modes).items():costs[i,:,index]=v
    return costs,rhs

def find_options(name,key,rows,verbose=False):
    doc,C,S,L,m,sets,Ms=case(name,key);pairs,modes,*_=layout(name,key)
    costs,rhs=compiled(name,key,rows)
    singles=np.all(costs<=rhs,axis=2)
    dom=[np.flatnonzero(v[:15])for v in singles]
    if verbose:
        print('domains',name,key,len(rows),list(map(len,dom)),flush=True)
        for i,choices in enumerate(dom):
            print(i,[','.join(''.join(map(str,pairs[k]))for k in modes[h])for h in choices])
    return dom

def reduce_matrix(costs,rhs):
    singles=(costs>rhs).reshape((-1,len(rhs)))
    # Keep a small witness cover of all singly forbidden modes.
    selected=[]
    while singles.any():
        v=int(np.argmax(singles.sum(0)))
        selected.append(v)
        singles[singles[:,v],:]=False
    valid=np.all(costs<=rhs,axis=-1)
    ct=np.where(valid[:,:,None],costs,0)
    idx=np.flatnonzero(ct.max(1).sum(0)>rhs)
    # Constraints inducing the same forbidden set on remaining choices
    # only have to be retained once.
    M=np.minimum(ct[:,:,idx],rhs[idx]+1)
    if len(idx):
        _,ix=np.unique(np.vstack([M.reshape(144,len(idx)),rhs[idx]]),return_index=True,axis=1)
        idx=idx[ix]
    return valid,idx,selected
def explore(name,key,rows,flags=2,verbose=False,proof=None):
    cost,rhs=compiled(name,key,rows)
    valid,idx,dead=reduce_matrix(cost,rhs)
    small=cost[:,:,idx].astype(np.int16);b=rhs[idx]
    if verbose:print(name,key,len(rows),'cuts',len(dead),len(idx),'domains',(valid[:,:-1].sum(1)).tolist(),flush=True)
    ok=[];covered=[];size=0
    for f in comb(range(9),flags):
        d=[[15] if i in f else np.flatnonzero(valid[i,:-1]).tolist()for i in range(9)]
        n=int(np.prod(list(map(len,d))))
        if not n:continue
        order=sorted(range(9),key=lambda i:len(d[i]))
        # Mark a cut the first time it is violated, and drop that subtree.
        Q=np.zeros((1,9),np.int8);costs=np.zeros((1,len(idx)),np.int16)
        for i in order:
            Q=np.repeat(Q,len(d[i]),0)
            Q[:,i]=np.tile(d[i],len(costs))
            costs=np.repeat(costs,len(d[i]),0)+small[i,Q[:,i]]
            if costs.size:
                fail=costs>b
                bad=fail.any(axis=1)
                if bad.any():
                    if proof is not None:covered.extend(idx[np.unique(np.argmax(fail[bad],axis=1))].tolist())
                    costs=costs[~bad];Q=Q[~bad]
            if not len(Q):break
        size+=n
        if len(Q):ok.append(Q)
    if proof is not None:proof.extend([rows[v]for v in sorted(set(covered+dead))])
    ans=np.vstack(ok)if ok else np.zeros((0,9),np.int8)
    if verbose:print('untouched',len(ans),'of',size,'with flags',flags,flush=True)
    return ans
def evaluate(name,key,opt,maxsec=90):
    d,C,S,L,m,sets,Ms=case(name,key)
    pairs,modes,terms,ins,slots=layout(name,key)
    edges=[ins[u,j]for u in range(m)if opt[u//L]!=15 for j in modes[opt[u//L]]]
    assert len(edges)==len(set(edges))
    H=np.zeros((len(edges),2*m),np.uint8)
    H[np.arange(len(edges))[:,None],np.array(edges)]=1
    ce,se=build_ext(C,S,H)
    x,z=(se,ce)if key=='X'else(ce,se)
    inp=dict(schema='cssdist.code.v1',name='input',n=x.shape[1],hx=sparse(x),hz=sparse(z))
    now=time.monotonic()
    folder=DIR/name/'general';folder.mkdir(parents=True,exist_ok=True)
    path=folder/(key+''.join(format(int(i),'x') for i in opt)+'.json')
    if path.exists():return read(path)
    with tempfile.TemporaryDirectory()as tmp:
        (Path(tmp)/'matrix.json').write_text(json.dumps(inp))
        cmd=[str(QEDIST),'certify','matrix.json','--sector',key.lower(),'--cutoff',str(d['d']-1),'--threads','1','--protocol','w30-auto','--timeout',str(maxsec),'--json']
        q=subprocess.run(cmd,capture_output=True,cwd=tmp,text=True)
    if q.returncode not in [0,10,75]:raise RuntimeError((q.returncode,q.stderr[:200]))
    o=json.loads(q.stdout)
    a=o.get('witness')
    print(key,path.stem,q.returncode,None if a is None else len(a),o.get('distance_lower_bound'),round(time.monotonic()-now,2),flush=True)
    if a is not None and len(a)<d['d']:
        support(ce,se,a)
        rec=dict(name=name,key=key,choice=list(map(int,opt)),proof=o,d=len(a),support=[t for t in a if t<2*m],
               hooks=[edges[t-2*m]for t in a if t>=2*m])
        put(path,rec)
        return rec
