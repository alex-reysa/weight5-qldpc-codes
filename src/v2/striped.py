"""Time-multiplex a pool of registers across overlapping check and flag lifetimes.
One row in the clock schedules an entire orbit of checks. No physical
ancilla identity persists beyond readout. Compatible with the cloud worker.
"""
from collections import defaultdict
from circuits import bulk,tests
import stim
import numpy as np

def plan(x,z,design,rounds):
    opp={'X':'Z','Z':'X'}
    n=x.shape[1];m=n//2;clock=design['clock']
    s=len(clock['Z']);L=m//s
    T=design['period'];capacity=design['capacity']
    assert s==len(clock['X'])and len(x)==len(z)==m==s*L
    E=defaultdict(list);live=[];points=[]
    H={'X':x,'Z':z}
    for r in range(rounds):
        for k in 'ZX':
            for i,g in enumerate(clock[k]):
                tick=r*T+g['t'];f=g['flag']
                assert f==(design['choice'][k][i]==-2)
                live.append((tick,tick+8 if f else tick+6,k,r,i,False))
                if f:live.append((tick+1,tick+7,k,r,i,True))
                points.append((k,i,r,tick,g['A'],f))
    # Greedy interval colouring is optimal on a line. A measurement and
    # the next reset may be consecutive. They never share a tick.
    owned={};ends=[-1]*capacity
    for a,b,k,r,i,isflag in sorted(live):
        assert min(ends)<a
        u=ends.index(min(ends));ends[u]=b
        owned[k,r,i,isflag]=list(range(n+u*L,n+(u+1)*L))
    acts=[[]for _ in range(n)]
    for k,i,r,t,row,f in points:
        h=H[k][i*L:(i+1)*L];idx=np.arange(i*L,(i+1)*L)
        offset=(k=='Z')*m
        cub=[]
        for j in row:
            seg=h[:,offset+j*L:offset+(j+1)*L]
            assert np.all(seg.sum(1)==1)and np.all(seg.sum(0)==1)
            cub.append((offset+j*L+seg.argmax(1)).tolist())
        cycle=[(m-offset+idx).tolist(),(m-offset+i*L+(np.arange(L)+(1 if k=='Z'else -1))%L).tolist()]
        seq=cycle+cub if k=='Z'else cub+cycle
        # The projected order is checked directly against the physical matrix.
        assert np.array_equal(np.sort(np.array(seq).T,axis=1),h.nonzero()[1].reshape(L,5))
        if not f:
            assert row[2 if k=='X'else 0]==design['choice'][k][i]
        a=owned[k,r,i,False]
        E[t].append(('R',k,r,i,a));E[t+(8 if f else 6)].append(('M',k,r,i,a))
        if f:
            q=owned[k,r,i,True]
            E[t+1].append(('rf',k,r,i,q));E[t+7].append(('mf',k,r,i,q))
            seq=[seq[0],q,*seq[1:4],q,seq[-1]]
        for dt,targets in enumerate(seq,1):
            if targets[0]<n:
                for j in targets:acts[j].append((t+dt,2*r+int(k=='X')))
            pairs=[v for a1,a2 in (zip(a,targets)if k=='X'else zip(targets,a))for v in (a1,a2)]
            E[t+dt].append(('CX',k,r,i,pairs))
    for q,history in enumerate(acts):
        assert len(history)==5*rounds
        assert [index for _,index in sorted(history)]==[2*r+j for r in range(rounds)for j,h in enumerate((z,x))for _ in range(int(h[:,q].sum()))]
    return E,L,n+capacity*L

def memory_clock(x,z,design,basis,rounds,p,model):
    E,L,N=plan(x,z,design,rounds)
    n=x.shape[1];m=n//2;data=list(range(n))
    opp={'X':'Z','Z':'X'};H={'X':x,'Z':z}
    C=H[basis];fault=opp[basis];D=tests(C,H[fault])
    si=model=='si1000';prep=2*p if si else p;read=5*p if si else p;idle=p/10 if si else p
    assert model in ('standard','si1000')
    c=stim.Circuit();allq=set(range(N));last=[-1]*m
    blocks=[[-1]*m for _ in range(rounds+1)];tags={}
    def reset(k,u):
        bulk(c,'RX'if k=='X'else 'R',u);bulk(c,'Z_ERROR'if k=='X'else 'X_ERROR',u,prep)
    def measure(k,u):
        j=c.num_measurements
        bulk(c,'Z_ERROR'if k=='X'else 'X_ERROR',u,read);bulk(c,'MX'if k=='X'else 'M',u)
        return list(range(j,j+len(u)))
    def det(v):
        j=c.num_detectors
        c.append('DETECTOR',[stim.target_rec(i-c.num_measurements)for i in v])
        return j
    def advance(used,mr):
        assert len(used)==len(set(used))and set(used)<=allq
        other=sorted(allq-set(used))
        if other:
            bulk(c,'DEPOLARIZE1',other,idle)
            if si and mr:bulk(c,'DEPOLARIZE1',other,2*p)
        c.append('TICK')
    reset(basis,data);advance(data,True)
    for t in range(max(E)+1):
        used=[];gates=[];mr=False
        for typ,k,r,i,u in E[t]:
            used+=u
            if typ=='CX':gates+=u;continue
            mr=True
            if typ in ('R','rf'):
                reset(k if typ=='R'else opp[k],u);continue
            ids=measure(k if typ=='M'else opp[k],u)
            for h,v in enumerate(ids):
                j=i*L+h
                if typ=='M'and k==basis:
                    assert blocks[r][j]==-1 and ((last[j]==-1)==(r==0))
                    blocks[r][j]=det([v]+([last[j]]if r else []));last[j]=v
                if typ=='mf'and k==fault:tags[det([v])]=(r,j,0)
        if gates:bulk(c,'CX',gates);bulk(c,'DEPOLARIZE2',gates,p)
        advance(used,mr)
    raw=measure(basis,data)
    for i,row in enumerate(C):blocks[-1][i]=det([last[i]]+[raw[j]for j in np.flatnonzero(row)])
    for i,v in enumerate(D):
        c.append('OBSERVABLE_INCLUDE',[stim.target_rec(raw[j]-c.num_measurements)for j in np.flatnonzero(v)],i)
    assert len(tags)==rounds*L*design['choice'][fault].count(-2)
    assert sorted([u for b in blocks for u in b]+list(tags))==list(range(c.num_detectors))
    assert c.num_qubits<=N
    return c,dict(blocks=blocks,flagmap=tags,logical=D)
