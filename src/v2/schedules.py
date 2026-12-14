"""Direct-gate memories with reverse simultaneous matchings or one reused bank.
The two channels follow src/circuits.py exactly. Flags are destructively read
and freshly reset between users. Every tick checks for qubit collisions.
"""
from circuits import bulk,memory,bits,tests
import numpy as np
import stim
def alternate(x,z,sch,basis,rounds=1,p=.001,model='standard',shared=False):
    n=x.shape[1];m=n//2;anc=sch['anc'];gates=sch['gates']
    assert len(x)==len(z)==m and sch['total']==n*2 and model in ('standard','si1000')
    assert bool(sch.get('simultaneous',False))!=shared
    opp={'X':'Z','Z':'X'};fault=opp[basis];data=list(range(n))
    H={'X':x,'Z':z};meas=H[basis];logical=tests(meas,H[fault])
    bank=list(range(2*n,2*n+m)) if shared else []
    c=stim.Circuit();si=model=='si1000'
    prep=2*p if si else p;read=5*p if si else p;idle=p/10 if si else p
    allq=set(range(sch['total']+len(bank)));record={};detmap=[];flagmap={};last={}
    def tick(used,mr=False):
        assert len(used)==len(set(used)) and not set(used)-allq
        rest=sorted(allq-set(used))
        if rest:
            bulk(c,'DEPOLARIZE1',rest,idle)
            if si and mr:bulk(c,'DEPOLARIZE1',rest,2*p)
        c.append('TICK')
    def reset(key,qs):
        bulk(c,'RX' if key=='X' else 'R',qs)
        bulk(c,'Z_ERROR' if key=='X' else 'X_ERROR',qs,prep)
    def measure(key,qs):
        bulk(c,'Z_ERROR' if key=='X' else 'X_ERROR',qs,read)
        off=c.num_measurements
        bulk(c,'MX' if key=='X' else 'M',qs)
        for j,u in enumerate(qs):record[u]=off+j
    def rec(idx):return stim.target_rec(int(idx-c.num_measurements))
    def det(ids):
        j=c.num_detectors;c.append('DETECTOR',[rec(i) for i in ids]);return j
    def chk(key):
        measure(key,anc[key])
        if key==basis:
            block=[]
            for u in anc[key]:
                block.append(det([record[u]]+([last[u]] if u in last else [])))
                last[u]=record[u]
            detmap.append(block)
    def cx(pairs):
        bulk(c,'CX',pairs);bulk(c,'DEPOLARIZE2',pairs,p);tick(pairs)
    def toggle(key):
        a,b=anc[key],bank
        if key=='Z':a,b=b,a
        cx([q for t in zip(a,b) for q in t])
    reset(basis,data);tick(data,True)
    if not shared:
        assert not gates['X',1] and not gates['Z',1]
        for t in range(rounds):
            for key in 'XZ':reset(key,anc[key])
            tick(anc['X']+anc['Z'],True)
            for a,b in zip(gates['X',0],gates['Z',0],strict=True):cx(a+b)
            for key in 'XZ':chk(key)
            tick(anc['X']+anc['Z'],True)
    else:
        # Stagger the X and Z blocks as usual. Finish the old check's flag
        # pair before starting the new pair. The outer data gates can overlap.
        for step in range(2*rounds+1):
            new='Z' if step%2==0 else 'X';old=opp[new]
            L=gates[new,0] if step<2*rounds else []
            R=gates[old,1] if step>0 else []
            assert len(gates[new,0])==len(gates[old,1]) in (2,3)
            if L:reset(new,anc[new]);tick(anc[new],True)
            cx((L[0] if L else [])+(R[0] if R else []))
            if R:
                for pairs in R[1:-1]:cx(pairs)
                toggle(old)
                measure(opp[old],bank)
                if old==fault:
                    for i,u in enumerate(bank):flagmap[det([record[u]])]=((step-1)//2,i,0)
                tick(bank,True)
            if L:
                reset(opp[new],bank);tick(bank,True);toggle(new)
            cx((L[1] if L else [])+(R[-1] if R else []))
            if L:
                for pairs in L[2:]:cx(pairs)
            if R:chk(old);tick(anc[old],True)
    measure(basis,data);end=[]
    for row,u in zip(meas,anc[basis]):
        end.append(det([last[u]]+[record[q] for q in row.nonzero()[0]]))
    detmap.append(end)
    for i,row in enumerate(logical):
        c.append('OBSERVABLE_INCLUDE',[rec(record[q]) for q in row.nonzero()[0]],i)
    return c,dict(blocks=detmap,flagmap=flagmap,logical=logical)
def build(x,z,sch,basis,rounds,p,model,kind):
    if kind in ('shared','mix'):return alternate(x,z,sch,basis,rounds,p,model,kind=='shared')
    return memory(x,z,sch,basis,rounds,p,model)

def choose_cubic_matching(x,z,sch,key,matching):
    """Fix the unused edge of the cubic hook pair, recolor the residual cycles."""
    from circuits import color
    m=len(x);n=x.shape[1];r=len(matching);L=m//r
    assert m*2==n and r*L==m and sorted(matching)==list(range(r))
    b=int(key=='Z');H=(z if b else x)[:,b*m:(b+1)*m]
    assert (H.sum(0)==3).all() and (H.sum(1)==3).all()
    mask=np.repeat(np.array(matching),L)[:,None]==np.arange(m)[None,:]//L
    chosen=H*mask;assert np.all(chosen.sum(0)==1) and np.all(chosen.sum(1)==1)
    layer=[(i,int(j)) for i,j in enumerate(np.argmax(chosen,axis=1))]
    residual=color(H-chosen);assert len(residual)==2
    layers=([layer]+residual) if b else (residual+[layer])
    def wire(i,j):
        u=sch['anc'][key][i];q=j+b*m
        return (q,u) if b else (u,q)
    sch['gates'][key,b]=[[q for i,j in items for q in wire(i,j)] for items in layers]
