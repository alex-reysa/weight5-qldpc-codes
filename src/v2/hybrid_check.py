"""Replay the combined tag projection and hook-extension certificate."""
from hybrid import *
from striped import memory_clock
from circuit_archive import certify_dem,record_file,structure,audit_faults,MODELS
from verify_static import check_rust
def probe(des,basis,rounds,model,record=False,save=False):
    name=des['name'];key='Z' if basis=='X'else 'X'
    d,C,S,L,m,sets,Ms=case(name,key)
    x,z=(S,C)if key=='X'else(C,S)
    ce,se,h,labels=extension(name,key,des['choice'][key])
    circ,I=memory_clock(x,z,des,basis,rounds,.001,model)
    D=I['logical'];H=se[len(S):,:2*m]
    I.update(logical=np.column_stack([D,D@H.T%2]))
    proof=certify_dem(circ,I,ce,se,d['witnesses'][key][0])
    dem=circ.detector_error_model()
    mask=audit_faults(dem,proof['witness'])
    assert mask==proof['observable_mask'] and proof['d_circ']==d['d']
    assert proof['groups']==len(I['flagmap'])
    desc=dict(basis=basis,rounds=rounds,model=model,qubits=circ.num_qubits,ticks=circ.num_ticks,
        nflags=len(I['flagmap']),detectors=circ.num_detectors,projection=proof,structure=structure(dem),
        errors=dem.num_errors,cx_layers=sum(op.name=='CX'for op in circ))
    if record:
        f=DIR/name/('memory_'+basis+'_'+str(rounds)+'_'+model)
        desc['files']=[record_file(f.with_suffix(s),str(v),save)for s,v in [('.stim.gz',circ),('.dem.gz',dem)]]
    return desc
def validate(name,save=False,resolve=True):
    folder=DIR/name;design=read(folder/'design.json')
    assert design['name']==name and design['capacity']==18
    recs=[]
    for key in 'XZ':
        d,C,S,L,m,sets,Ms=case(name,key)
        opt=design['choice'][key]
        assert any(all(p==-2 or p==v for p,v in zip(opt,mat,strict=True))for mat in Ms)
        f=''.join('f'if v==-2 else str(v)for v in opt)+'.json'
        cert=read(folder/key/f)
        assert cert['choice']==opt and cert['d']==d['d'] and cert['key']==key and cert['name']==name
        ce,se,h,labels=extension(name,key,opt);a,b=(se,ce)if key=='X'else(ce,se)
        proof=cert['proof']
        if resolve:
            result=solve(a,b,key,timeout=5400)
            check_rust(proof,result,key,ce,se,d['d'])
        assert proof['exact_distance']==proof['distance_lower_bound']==proof['distance_upper_bound']==d['d']
        witness(ce,se,proof['witness'],d['d'])
        for t in (1,d['d']):
            p=[probe(design,'Z'if key=='X'else 'X',t,model,True,save)for model in MODELS]
            assert p[0]['structure']==p[1]['structure']
            recs.extend(p)
    if save:put(folder/'archive.json',recs)
    assert recs==read(folder/'archive.json')
    print('PASS hybrid',name,design['period'],recs[2]['qubits'],recs[2]['ticks'],flush=True)
if __name__=='__main__':
    for n in sys.argv[1:]:
        if n.startswith('qc_'):validate(n,'save'in sys.argv,'fast'not in sys.argv)
