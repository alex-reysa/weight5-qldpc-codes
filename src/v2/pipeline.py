"""Compressed schedules for a staggered regular bipartite CSS memory.
At steady state each check costs seven ticks without flags or nine with
one dedicated flag. An active flag occupies seven consecutive slots, from
reset through readout. Interleaving solves the shared-register constraints.
"""
from collections import defaultdict
from circuits import bulk,tests
import numpy as np
import stim
PERIOD={'bare7':7,'flag9':9,'shared14':14,'recycled16':16}
OFFSET={'bare7':2,'flag9':3,'shared14':7,'recycled16':8}
def pipeline(x,z,sch,basis,rounds,p,model,kind):
    d=PERIOD[kind];shift=OFFSET[kind];flag=kind!='bare7'
    n=x.shape[1];m=n//2
    assert n==2*m==len(x)+len(z) and len(x)==len(z) and sch['total']==2*n
    assert model in ('standard','si1000') and basis in 'XZ' and rounds>=1
    opp={'X':'Z','Z':'X'};anc=sch['anc'];gates=sch['gates']
    sizes=[[len(gates[k,j]) for j in (0,1)] for k in 'XZ']
    assert sizes in ([[3,2],[2,3]],[[2,3],[3,2]])
    data=list(range(n))
    q=2*n+(n if d==9 else m if d==14 else 0)
    flags={}
    for k in 'ZX':
        if d==16:flags[k]=anc[opp[k]]
        elif flag:
            first=2*n+(m if k=='Z' and d==9 else 0)
            flags[k]=list(range(first,first+m))
    allq=set(range(q));H={'X':x,'Z':z};meas=H[basis];fault=opp[basis]
    logical=tests(meas,H[fault]);blocks=[];tags={}
    si=model=='si1000';prep=2*p if si else p;read=5*p if si else p;idle=p/10 if si else p
    c=stim.Circuit();events=defaultdict(list)
    # Each register is reset exactly once before any use. The final flag
    # toggle commutes with subsequent operations on the measurement qubit.
    for r in range(rounds):
        for k in 'ZX':
            start=r*d+(shift if k=='X' else 0)
            seq=gates[k,0]+gates[k,1]
            if sizes[0][0]==2:seq=seq[::-1]
            assert all(len(a)==n for a in seq)
            events[start].append(('R',k,anc[k],r))
            events[start+(8 if flag else 6)].append(('M',k,anc[k],r))
            if flag:
                events[start+1].append(('rf',k,flags[k],r))
                events[start+7].append(('mf',k,flags[k],r))
                v=[w for uv in (zip(anc[k],flags[k]) if k=='X' else zip(flags[k],anc[k])) for w in uv]
                seq=[seq[0],v,*seq[1:4],v,seq[4]]
            for j,layer in enumerate(seq,1):events[start+j].append(('CX',k,layer,r))
    def reset(k,u):
        bulk(c,'RX' if k=='X' else 'R',u);bulk(c,'Z_ERROR' if k=='X' else 'X_ERROR',u,prep)
    def measure(k,u):
        j=c.num_measurements
        bulk(c,'Z_ERROR' if k=='X' else 'X_ERROR',u,read);bulk(c,'MX' if k=='X' else 'M',u)
        return list(range(j,j+len(u)))
    def detector(ids):
        j=c.num_detectors;c.append('DETECTOR',[stim.target_rec(i-c.num_measurements) for i in ids]);return j
    def tick(used,mr):
        assert len(used)==len(set(used)) and set(used)<=allq
        other=sorted(allq-set(used))
        if other:
            bulk(c,'DEPOLARIZE1',other,idle)
            if si and mr:bulk(c,'DEPOLARIZE1',other,2*p)
        c.append('TICK')
    reset(basis,data);tick(data,True);prev=None
    for t in range(max(events)+1):
        used=[];pairs=[];mr=False
        for typ,k,u,r in events[t]:
            used+=u
            if typ=='CX':pairs+=u;continue
            mr=True
            if typ in ('R','rf'):
                reset(k if typ=='R' else opp[k],u);continue
            v=measure(k if typ=='M' else opp[k],u)
            if typ=='M' and k==basis:
                assert r==len(blocks)
                blocks.append([detector([w]+([prev[i]] if r else [])) for i,w in enumerate(v)])
                prev=v
            elif typ=='mf' and k==fault:
                for i,w in enumerate(v):tags[detector([w])]=(r,i,0)
        if pairs:
            bulk(c,'CX',pairs);bulk(c,'DEPOLARIZE2',pairs,p)
        tick(used,mr)
    raw=measure(basis,data)
    blocks.append([detector([prev[i]]+[raw[j] for j in np.flatnonzero(row)]) for i,row in enumerate(meas)])
    for j,v in enumerate(logical):
        c.append('OBSERVABLE_INCLUDE',[stim.target_rec(raw[i]-c.num_measurements) for i in np.flatnonzero(v)],j)
    assert c.num_qubits==q and len(tags)==flag*rounds*m
    assert c.num_ticks==1+(rounds-1)*d+shift+(9 if flag else 7)
    return c,dict(blocks=blocks,flagmap=tags,logical=logical)
