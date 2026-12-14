"""Exact unflagged clocks with choices depending on the residue of each check.
Verify a full extension permutation for each sector, including every check
and every auxiliary row. A single unhinted solve then covers both sectors.
The unfolded fault sets are found separately on all eight actual DEMs.
"""
from strong_clock import *
from circuit_archive import record_file,audit_faults,structure,MODELS
from verify_static import check_rust
from codes import witness
import bare

def schedule(design,k,S,H):
    m,n=S.shape
    anc=[n+j for j in range(m)]
    slots=[[]for _ in range(5)]
    for j,r in enumerate(design['clock'][k]):
        assert r['flag'] is False
        v=np.flatnonzero(S[j*H])
        for b in range(H):
            i=j*H+b
            row=(v//H*H+(v+b)%H).tolist()
            assert sorted(row)==np.flatnonzero(S[i]).tolist()
            for unit,y in enumerate(r['A']):
                t=row[y];slots[unit].extend((anc[i],t)if k=='X'else(t,anc[i]))
    return dict(anc={k:anc},gates={(k,0):slots,(k,1):[]})

def transport(n,base,k,idx,a,b,C,S,h,v):
    def same(X,Y):return sorted(map(bytes,X))==sorted(map(bytes,Y))
    q,m=len(idx),len(C)
    count=q+len(v)
    hx={tuple(np.flatnonzero(r).tolist()):q+j for j,r in enumerate(h)}
    assert len(hx)==len(h)==len(v)==q
    inverse=np.argsort(idx)
    L=load_doc(n)['spec']['L']
    for flip,g in permute(n):
        if flip!=(k!=base['key']):continue
        for w in range(L):
            image=inverse[g//L*L+(g+w)%L]
            nxt=[hx.get(tuple(sorted([image[i],image[j]])),-1)for i,j in v]
            if -1 in nxt:continue
            sigma=np.r_[image,nxt]
            assert sorted(sigma.tolist())==list(range(count))
            assert same(a,C[:,sigma]) and same(b,S[:,sigma])
            dist=base['d']
            wh=sigma[base['proof']['witness']].tolist()
            witness(C,S,wh,dist)
            return sigma.tolist(),dict(base['proof'],witness=wh)
    raise AssertionError('missing sector isomorphism')

def staggered(x,z,spec,H,basis,r,p,model):
    from circuits import memory
    n=x.shape[1];m=n//2
    gates={};anc={}
    for k,S in [('X',x),('Z',z)]:
        extra=m if k=='Z'else 0
        sch=schedule(spec,k,S,H)
        anc[k]=[u+extra for u in sch['anc'][k]]
        layer=[[t+extra if t>=n else t for t in row]for row in sch['gates'][k,0]]
        count=2 if k=='Z'else 3
        gates[k,0],gates[k,1]=layer[:count],layer[count:]
        for phase in (0,1):
            for row in gates[k,phase]:
                assert sorted(t for t in row if t<n)==list(range(phase*m,phase*m+m))
    a=dict(n=n,total=2*n,anc=anc,flags={'X':[],'Z':[]},gates=gates)
    return memory(x,z,a,basis,r,p,model)

def archive(n,name,save=False,resolve=True,join=False):
    directory=DIR/n/'refine'/name
    spec=read(directory/'design.json');p=spec['refine']
    base=read(DIR/n/'refine'/'exact'/spec['source'])
    assert n==spec['name']==base['code'] and spec['capacity']==18*p and spec['period']>=7
    assert base['period']==p and load_doc(n)['spec']['L']%p==0
    x,z,idx,H=reindex(n,p);d=load_doc(n)['d']
    key=base['key'];dist=base['d']
    a,b,v=locations(n,key,p,base['choice'])
    pr=base['proof']
    assert pr['exact_distance']==pr['distance_lower_bound']==pr['distance_upper_bound']==dist and 21<=dist<=d
    assert spec['choice'][key]==convert(n,key,p,base['choice'])
    assert pr['coverage_scope']=='full' and pr['witness_source']=='search'
    fresh=solve(*((b,a)if key=='X'else(a,b)),key,timeout=9000) if resolve else pr
    check_rust(pr,fresh,key,a,b,dist)
    if join:
        assert name=='seven21'
        directory=directory.parent/'five21'
        if save:directory.mkdir(exist_ok=True)
    item={};observations=[]
    for k in 'XZ':
        basis='Z'if k=='X'else'X'
        C,S=(z,x)if k=='X'else(x,z)
        sch=schedule(spec,k,S,H)
        ce,se,h=bare.extension(sch,C,S,k)
        sigma,proof=transport(n,base,k,idx,a,b,ce,se,h,v)
        item[k]=sigma
        for r in [1,d]:
            for model in MODELS:
                circ,I=staggered(x,z,spec,H,basis,r,.001,model) if join else memory_clock(x,z,spec,basis,r,.001,model)
                result=bare.prove(circ,I,C,S,sch,k,'input',solver=lambda *_:proof)
                dem=circ.detector_error_model()
                assert result['distance']==dist and not I['flagmap']
                mask=audit_faults(dem,result['fault_witness'])
                hs=structure(dem)
                if model=='si1000':assert observations[-1]['structure']==hs
                f=directory/f'memory_{basis}_{r}_{model}'
                files=[record_file(f.with_suffix(ext),str(body),save)for ext,body in [('.stim.gz',circ),('.dem.gz',dem)]]
                observations.append(dict(basis=basis,rounds=r,model=model,qubits=circ.num_qubits,ticks=circ.num_ticks,
                    detectors=circ.num_detectors,structure=hs,errors=dem.num_errors,logical_mask=mask,
                    cx_layers=sum(t.name=='CX'for t in circ),bare=result,files=files))
                print(n,name,k,r,model,circ.num_qubits,circ.num_ticks,result['distance'],flush=True)
    ticks=observations[0]['ticks']
    if join:
        assert all(w['cx_layers']==5*w['rounds']+2 and w['ticks']==9*w['rounds']+3 for w in observations)
    elif name=='seven21':
        assert ticks==10 and all(w['cx_layers']==7*w['rounds']for w in observations)
    assert len(observations)==8 and all(w['qubits']==2*len(idx) and w['ticks']==ticks+(9 if join else spec['period'])*(w['rounds']-1)for w in observations)
    for file,data in [('permutations',item),('archive',observations)]:
        path=directory/(file+'.json')
        if save:put(path,data)
        else:assert data==read(path)
    print('PASS two transported extensions and eight DEMs',n,name,ticks,flush=True)
def prepare(n,name,src):
    d=DIR/n/'refine'
    out=d/name;out.mkdir(exist_ok=True)
    put(out/'design.json',read(d/'fast'/src))
    archive(n,name,True,False)
if __name__=='__main__':
    n=PEAK if sys.argv[1]=='396'else NEXT
    if 'save'in sys.argv:prepare(n,sys.argv[2],sys.argv[3])
    else:archive(n,sys.argv[2],False,'quick'not in sys.argv)
