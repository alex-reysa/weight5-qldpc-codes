"""Static checks plus a graph distance proof restricted to single-sector patches."""
from circuit_archive import *
from bench import surface
from rotated import patch
from collections import deque
DIST=list(range(12,23))
def compare_template(d,b):
    c=stim.Circuit.generated('surface_code:rotated_memory_'+b.lower(),distance=d,rounds=1)
    edges=[];q={}
    for op in c:
        u=[w.value for w in op.targets_copy()]
        if op.name=='QUBIT_COORDS':q[u[0]]=op.gate_args_copy()
        if op.name=='H':xs=u
        if op.name=='CX':edges.extend(zip(u[::2],u[1::2]))
        if op.name=='MR':anc=u
        if op.name in ('M','MX'):data=u
    assert len(q)==len(anc)+len(data)==2*d*d-1
    rows={i:[] for i in anc}
    for u,v in edges:
        if u in anc:assert u in xs
        else:u,v=v,u;assert u not in xs
        assert v in data
        i,j=map(int,q[v]);rows[u].append(d*((j-1)//2)+(i-1)//2)
    assert tuple([[sorted(rows[t]) for t in anc if (t in xs)==x] for x in [True,False]])==patch(d)
def graph_certificate(dem):
    """Every logical edge joins the second boundary. A path is necessary and sufficient."""
    m=dem.num_detectors;adj=[[] for _ in range(m+2)]
    for i,(ds,obs,p) in enumerate(events(dem)):
        assert 0<p<.5 and len(ds) in (1,2) and obs in ([],[0])
        if len(ds)==2:
            assert not obs
            u,v=ds
        else:u=ds[0];v=m+len(obs)
        adj[u].append((v,i));adj[v].append((u,i))
    parent={m:None};queue=deque([m])
    while queue:
        u=queue.popleft()
        if u==m+1:break
        for v,i in adj[u]:
            if v not in parent:
                parent[v]=(u,i);queue.append(v)
    path=[];j=m+1
    while j!=m:
        j,e=parent[j];path.append(e)
    assert audit_faults(dem,path)==1
    return path
def one_surface(d,save=True):
    folder=CIR/f'rot{d}';folder.mkdir(exist_ok=True)
    data={}
    for b in 'XZ':
        compare_template(d,b);proofs=[]
        for t in [1,d]:
            for model in MODELS:
                c=surface(d,b,.001,model,t);A=c.detector_error_model()
                assert len({u.value for gate in c for u in gate.targets_copy() if u.is_qubit_target})==2*d*d-1
                path=graph_certificate(A);assert len(path)==d
                files=[record_file(folder/f'rot_{b}_{t}_{model}.{suffix}.gz',str(v),save) for suffix,v in [('stim',c),('dem',A)]]
                proofs.append(dict(rounds=t,noise=model,files=files,structure=structure(A),d_circ=d,qubits=2*d*d-1,ticks=c.num_ticks,
                                   errors=A.num_errors,detectors=c.num_detectors,witness=path))
        data[b]=proofs
    if save:put(folder/'proof.json',data)
    else:assert read(folder/'proof.json')==data
    print('rot',d,'ok',flush=True)
def static(d):
    doc=certify(dict(family='rotated',d=d),f'rot{d}',independent=False)
    assert doc['k']==1 and doc['distances']=={'X':d,'Z':d}
    put(OUT/'controls'/f'rot{d}.json',doc)
    print(d,doc['distances'],flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(static,DIST));list(pool.map(one_surface,DIST))
