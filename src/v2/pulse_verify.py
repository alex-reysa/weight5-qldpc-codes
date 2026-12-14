"""Fixed clock, extension, unfolded circuit witnesses and sector-specific cuts."""
from pulse_clock import *
from circuit_archive import MODELS,certify_dem,audit_faults,record_file,structure
from verify_static import check_rust
ROOTMASK=DIR/N
def untagged(design,key,S,C,slots,L,H,ce,se,hooks,proof):
    # The physical ancilla can change across resets. Relabel the five
    # interactions of each lifetime with its check index for bare.py.
    n=S.shape[1];m=len(S)
    anc=[n+j for j in range(m)];seq=[[]for j in range(5)]
    for i,row in enumerate(slots):
        for j,v in enumerate(design['clock'][key][i//L]['A']):
            seq[j].extend([anc[i],row[v]] if key=='X'else[row[v],anc[i]])
    sch=dict(anc={key:anc},gates={(key,0):seq,(key,1):[]})
    cc,ss,hh=bare.extension(sch,C,S,key)
    # Reindex the same certified matrix with bare.py's sorted hook dictionary.
    ordered=[tuple(np.flatnonzero(t).tolist())for t in hh]
    assert sorted(hooks)==ordered
    p=np.asarray([hooks.index(w)for w in ordered])
    assert np.array_equal(hh,H[p])
    cols=np.r_[np.arange(n),n+p];rows=np.r_[np.arange(m),m+p]
    assert np.array_equal(cc,ce[:,cols]) and np.array_equal(ss,se[rows][:,cols])
    w=np.argsort(cols)[proof['witness']].tolist();witness(cc,ss,w,16)
    return sch,dict(proof,witness=w)
def archive(label='cycle11',save=False,resolve=True):
    directory=ROOTMASK/label;design=read(directory/'design.json')
    assert design['name']==N and design['capacity']==42
    period=design['period']
    rows=[]
    for key in 'XZ':
        d,C,S,L,m,sets,M=case(N,key)
        x,z=(S,C)if key=='X'else(C,S)
        basis='Z'if key=='X'else'X'
        pairs,modes,inv,table,slots=layout(N,key)
        order=design['choice'][key]
        assert len(order)==m//L==21 and all(not v or tuple(v) in modes for v in order)
        count=order.count([])
        if label=='cycle11':
            assert count=={'X':9,'Z':6}[key] and period==11
            for i,w in enumerate(order):
                assert not w or inv[sets[i*L][-1]][1] in w
        hooks=[table[i,j]for i in range(m)for j in order[i//L]]
        assert len(hooks)==2*L*(21-count)==len(set(hooks))
        H=np.zeros((len(hooks),2*m),np.uint8);H[np.arange(len(hooks))[:,None],np.array(hooks)]=1
        ce,se=build_ext(C,S,H)
        fn=directory/(key+'.json')
        if save:
            r=value((N,key,order));assert r['d']==16
            put(fn,r)
        rec=read(fn);assert rec['name']==N and rec['key']==key and rec['choice']==order and rec['d']==d['d']
        proof=rec['proof']
        if resolve:
            rp=solve(*((se,ce)if key=='X'else(ce,se)),key,timeout=3600)
            check_rust(proof,rp,key,ce,se,16)
        assert proof['exact_distance']==proof['distance_lower_bound']==proof['distance_upper_bound']==16
        witness(ce,se,proof['witness'],16)
        assert rec['hooks']==[list(hooks[i-2*m])for i in proof['witness']if i>=2*m]
        assert rec['support']==[i for i in proof['witness']if i<2*m]
        if not count:sch,reindexed=untagged(design,key,S,C,slots,L,H,ce,se,hooks,proof)
        for t in (1,16):
            for model in MODELS:
                circ,I=memory_clock(x,z,design,basis,t,.001,model)
                if not count:
                    alt=bare.prove(circ,I,C,S,sch,key,'input',solver=lambda *_:reindexed)
                    assert alt['distance']==16 and audit_faults(circ.detector_error_model(),alt['fault_witness'])
                D=I['logical'];I.update(logical=np.column_stack([D,D@H.T%2]))
                v=certify_dem(circ,I,ce,se,d['witnesses'][key][0])
                dem=circ.detector_error_model()
                assert audit_faults(dem,v['witness'])==v['observable_mask'] and v['d_circ']==16
                assert v['groups']==len(I['flagmap'])==count*t*L
                if not count:v.update(bare=alt)
                h=structure(dem)
                if model=='si1000':assert rows[-1]['structure']==h
                f=directory/f'memory_{basis}_{t}_{model}'
                files=[record_file(f.with_suffix(s),str(q),save)for s,q in [('.stim.gz',circ),('.dem.gz',dem)]]
                rows.append(dict(basis=basis,rounds=t,model=model,qubits=circ.num_qubits,ticks=circ.num_ticks,
                           detectors=circ.num_detectors,projection=v,structure=h,errors=dem.num_errors,
                           cx_layers=sum(op.name=='CX'for op in circ),files=files))
                print(label,key,t,model,circ.num_qubits,circ.num_ticks,v['d_circ'],flush=True)
    assert all(u['qubits']==504 and u['ticks']==rows[0]['ticks']+(u['rounds']-1)*period for u in rows)
    if save:put(directory/'archive.json',rows)
    assert rows==read(directory/'archive.json')
    print('PASS',label,len(rows),flush=True)
if __name__=='__main__':archive(sys.argv[1],'save'in sys.argv,'quick'not in sys.argv)
