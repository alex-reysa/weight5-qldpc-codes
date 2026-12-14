"""Staggered CSS extraction, Stim DEM generation, and exact flag reduction."""
import itertools as it
from collections import defaultdict
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
import stim
from exact import tests,dense
from flagsearch import find

def bulk(program,name,qubits,arg=None):
    """Avoid pybind's per-target overload resolution on very wide layers."""
    if not len(qubits):return
    a='' if arg is None else '('+str(float(arg))+')'
    program += stim.Circuit(name+a+' '+' '.join(map(str,qubits)))

def color(a):
    """Edge-color a bipartite incidence graph by padding to a regular multigraph."""
    r,c=a.shape;size=max(r,c)
    b=np.zeros((size,size),np.int32);b[:r,:c]=a
    deg=int(max(b.sum(0).max(),b.sum(1).max()))
    rows=np.repeat(np.arange(size),deg-b.sum(1))
    cols=np.repeat(np.arange(size),deg-b.sum(0))
    np.add.at(b,(rows,cols),1)
    remain=a.copy();out=[]
    for _ in range(deg):
        mat=maximum_bipartite_matching(csr_matrix(b),perm_type='column')
        assert np.all(mat>=0)
        b[np.arange(size),mat]-=1
        layer=[]
        for i,j in enumerate(mat[:r]):
            if j<c and remain[i,j]:
                remain[i,j]=0;layer.append((i,int(j)))
        out.append(layer)
    assert not remain.any()
    return out

def schedule(x,z,left,flagged=True):
    n=x.shape[1];count=n;anc={};flags={};checks={'X':x,'Z':z}
    for a,H in checks.items():
        anc[a]=list(range(count,count+len(H)));count+=len(H)
    halves={};counts=[0,0]
    for a,H in checks.items():
        for b in (0,1):
            idx=np.flatnonzero(left if b==0 else ~left)
            layers=color(H[:,idx])
            halves[a,b]=[[(i,int(idx[j])) for i,j in layer] for layer in layers]
            phase=b^(a=='Z')
            counts[phase]=max(counts[phase],len(layers))
    extras=[[0]*d for d in counts];cx=defaultdict(list)
    for a,H in checks.items():
        flags[a]=[]
        lines=[[] for _ in H]
        for b in (0,1):
            phase=b^(a=='Z')
            for t,layer in enumerate(halves[a,b]):
                for i,q in layer:lines[i].append((b,phase,t,q))
        for i,line in enumerate(lines):
            p,f=find(len(line)) if flagged else ((),())
            group=list(range(count,count+len(f)//2));count+=len(group)
            flags[a].append(group);root=anc[a][i]
            for j,(b,phase,t,q) in enumerate(line,1):
                items=[q]+[group[v] for u,v in zip(p,f) if u==j]
                extras[phase][t]=max(extras[phase][t],len(items)-1)
                for e,other in enumerate(items):
                    pair=(root,other) if a=='X' else (other,root)
                    cx[a,b,t,e].extend(pair)
    gates={}
    for a,b in it.product('XZ',(0,1)):
        gates[a,b]=[cx[a,b,t,e] for t,v in enumerate(extras[b^(a=='Z')]) for e in range(v+1)]
    return dict(n=n,total=count,anc=anc,flags=flags,gates=gates,depth=sum(1+v for h in extras for v in h))

def memory(x,z,sch,basis,rounds=1,p=.001,model='standard'):
    """Direct-CX memory. Z_L, (Z_R + X_L), (X_R + next Z_L), ..."""
    n=sch['n'];anc=sch['anc'];flags=sch['flags'];gates=sch['gates']
    opp={'X':'Z','Z':'X'};fault=opp[basis];data=list(range(n))
    H={'X':x,'Z':z};meas=H[basis];logical=tests(meas,H[fault])
    c=stim.Circuit();si=model=='si1000'
    prep=2*p if si else p;read=5*p if si else p;idle=p/10 if si else p
    allq=set(range(sch['total']));record={};detmap=[];flagmap={};last={}
    def tick(used,mr=False):
        assert len(used)==len(set(used))
        rest=sorted(allq-set(used))
        if rest:
            bulk(c,'DEPOLARIZE1',rest,idle)
            if si and mr:bulk(c,'DEPOLARIZE1',rest,2*p)
        c.append('TICK')
    def reset(key,qs):
        if qs:
            bulk(c,'RX' if key=='X' else 'R',qs)
            bulk(c,'Z_ERROR' if key=='X' else 'X_ERROR',qs,prep)
    def measure(key,qs):
        if not qs:return
        bulk(c,'Z_ERROR' if key=='X' else 'X_ERROR',qs,read)
        off=c.num_measurements
        bulk(c,'MX' if key=='X' else 'M',qs)
        for j,u in enumerate(qs):record[u]=off+j
    def rec(idx):return stim.target_rec(int(idx-c.num_measurements))
    def det(ids):
        j=c.num_detectors;c.append('DETECTOR',[rec(i) for i in ids]);return j
    def read_check(key,t):
        measure(key,anc[key])
        measure(opp[key],sum(flags[key],[]))
        if key==basis:
            block=[]
            for j,u in enumerate(anc[key]):
                block.append(det([record[u]]+([last[u]] if u in last else [])))
                last[u]=record[u]
            detmap.append(block)
        if key==fault:
            for i,group in enumerate(flags[key]):
                for j,u in enumerate(group):flagmap[det([record[u]])]=(t,i,j)
    reset(basis,data);tick(data,True)
    for step in range(2*rounds+1):
        first='Z' if step%2==0 else 'X';second=opp[first]
        active=[]
        if step>=2:
            read_check(first,step//2-1)
            active+=anc[first]+sum(flags[first],[])
        if step<2*rounds:
            # Reset following measurement in a separate tick when reusing ancillas.
            if active:tick(active,True);active=[]
            reset(first,anc[first]);reset(second,sum(flags[first],[]))
            active+=anc[first]+sum(flags[first],[])
        tick(active,True)
        parts=[]
        if step<2*rounds:parts.append(gates[first,0])
        if step>0:parts.append(gates[second,1])
        for group in zip(*parts,strict=True):
            pairs=sum(group,[])
            if pairs:
                bulk(c,'CX',pairs);bulk(c,'DEPOLARIZE2',pairs,p)
            tick(pairs)
    read_check('X',rounds-1);tick(anc['X']+sum(flags['X'],[]),True)
    measure(basis,data);end=[]
    for row,u in zip(meas,anc[basis]):
        end.append(det([last[u]]+[record[q] for q in row.nonzero()[0]]))
    detmap.append(end)
    for i,row in enumerate(logical):
        c.append('OBSERVABLE_INCLUDE',[rec(record[q]) for q in row.nonzero()[0]],i)
    return c,dict(blocks=detmap,flagmap=flagmap,logical=logical)

def events(dem):
    for e in dem.flattened():
        if e.type!='error':continue
        ds=[];obs=[]
        for u in e.targets_copy():
            if u.is_relative_detector_id():ds.append(u.val)
            elif u.is_logical_observable_id():obs.append(u.val)
        yield ds,obs,e.args_copy()[0]

def bits(v):
    a=0
    for i in v:a^=1<<int(i)
    return a

def certify_dem(c,info,check,stab,witness):
    """Project *every* DEM column. The XOR over time leaves final data syndrome.
    When flag parity is zero within a group, its projected signature can be
    replaced by at most its cost in data columns. For larger subsets use the
    check complement, and for smaller subsets exhaust all distinct signatures.
    """
    dem=c.detector_error_model()
    rows={d:j for block in info['blocks'] for j,d in enumerate(block)}
    flags=info['flagmap'];m=len(check)
    assert set(rows).isdisjoint(flags) and len(rows)+len(flags)==c.num_detectors
    mat=np.vstack([check,info['logical']])
    sig=[bits(col.nonzero()[0]) for col in mat.T]
    singles=set(sig)|{0};groups=defaultdict(set);actual={};nevents=0
    for idx,(ds,obs,_) in enumerate(events(dem)):
        nevents+=1
        val=bits(rows[d] for d in ds if d in rows)^(bits(obs)<<m)
        tags=[flags[d] for d in ds if d in flags]
        if not tags:
            assert val in singles
        else:
            key=tags[0][:2]
            assert all(t[:2]==key for t in tags)
            groups[key].add((bits(t[2] for t in tags),val))
        actual[bits(ds),bits(obs)]=idx
    subsets=0
    for (_,i),g in groups.items():
        support=stab[i].nonzero()[0]
        assert len(support)<=8
        dist={}
        for r in range(len(support)//2+1):
            for comb in it.combinations(support,r):
                a=0
                for v in comb:a^=sig[v]
                dist.setdefault(a,r)
        assert all(v in dist for _,v in g)
        for r in range(2,len(support)//2):
            for tup in it.combinations(g,r):
                tag=val=0
                for u,v in tup:tag^=u;val^=v
                if not tag:
                    subsets+=1
                    assert dist[val]<=r
    chosen=[]
    for q in witness:
        ds=bits(info['blocks'][-1][j] for j in check[:,q].nonzero()[0])
        chosen.append(actual[ds,sig[q]>>m])
    assert len(set(chosen))==len(witness)
    dets=obs=0
    for i,(ds,ls,_) in enumerate(events(dem)):
        if i in chosen:dets^=bits(ds);obs^=bits(ls)
    assert not dets and obs
    return dict(faults=nevents,groups=len(groups),short_zero_flag_subsets=subsets,
                witness=chosen,observable_mask=obs,d_circ=len(chosen))

def make(doc,left=None,flagged=True):
    n=doc['n'];x,z=[dense(doc['h'+a],n) for a in 'xz']
    if left is None:left=np.arange(n)<n//2
    s=schedule(x,z,left,flagged)
    return x,z,s
