"""Regenerate schedules, enumerate physical DEM columns and certify both bounds."""
from hook_scan import *
from schedules import build,choose_cubic_matching
from circuits import memory,certify_dem,events,bits
from concurrent.futures import ProcessPoolExecutor
import gzip,os,re,stim
from pipeline import pipeline,PERIOD
CIR=OUT/'circuit'
MODELS=('standard','si1000')
HEAD=['qc_300_8_15','clp_320_8_16_small','clp_360_8_18','clp_360_6_20']
PRIOR=['prior180','prior192','prior240','prior288','prior264','prior300','ibm_144_12_12']
def selection(name):
    choices=[];scores=[]
    for key in 'XZ':
        d=[read(SCAN/name/f'lr_{j}_{key}.json')['d'] for j in range(3)]
        choices.append(d.index(max(d)));scores.append(d)
    return choices,scores
MATCH={'mask_252_6_16':{'X':801,'Z':61},'qc_378_6_21':{'X':26,'Z':25},'qc_342_6_19':{'X':4,'Z':31},'qc_340_8_17':{'X':51,'Z':45},'qc_400_8_19':{'X':55,'Z':43}}
def ordinary(kind):
    if kind=='bare7':return 'bare'
    if kind in PERIOD:return 'shared'
    return kind
def assemble(x,z,s,basis,t,p,model,kind):
    return (pipeline if kind in PERIOD else build)(x,z,s,basis,t,p,model,kind)
def chosen_match(name,key):
    return read(SCAN/name/'match'/f'{key}_{MATCH[name][key]}.json')
def compile_schedule(name,kind,initial=False):
    doc=load_doc(name);choices,scores=selection(name)
    kind=ordinary(kind)
    if kind=='bare':
        x,z,s=bare_lr(doc,choices)
        if name in MATCH and not initial:
            for k in 'XZ':choose_cubic_matching(x,z,s,k,chosen_match(name,k)['choice'])
    elif kind=='shared':
        # The staged worker uses the generated colouring directly for every
        # pipelined, flagged order. bare_lr's defaults change the colouring
        # when the degree-three block is on the opposite side (192,420).
        x,z,s=make(doc,flagged=False)
    elif kind=='flag':x,z,s=make(doc,flagged=True)
    else:raise ValueError(kind)
    return doc,x,z,s
def record_file(path,text,save):
    data=text.encode()
    if save:path.write_bytes(gzip.compress(data,compresslevel=6,mtime=0))
    else:assert gzip.decompress(path.read_bytes())==data,path
    return dict(file=path.name,sha256=hashlib.sha256(data).hexdigest())
def structure(dem):
    return hashlib.sha256(re.sub(rb'error\([^()]*\)',b'E',str(dem).encode())).hexdigest()
def audit_faults(dem,indices):
    assert len(indices)==len(set(indices))
    parity=obs=0
    need=set(indices)
    for i,(ds,ls,p) in enumerate(events(dem)):
        assert 0<p<.5
        if i in need:
            parity^=bits(ds);obs^=bits(ls);need.remove(i)
    assert not need and obs and not parity
    return obs
def one(name,kind,basis,save=True,resolve=False,initial=False):
    start=time.monotonic()
    if initial:
        assert not save and name=='qc_400_8_19' and kind in ('bare','flag','shared')
    doc,x,z,s=compile_schedule(name,kind,initial);q=doc['n'];d=doc['d']
    folder=SCAN/name/'lr_archive' if initial else CIR/name
    if save:folder.mkdir(parents=True,exist_ok=True)
    path=folder/f'{kind}_{basis}.json'
    key,check,stab=('X',z,x) if basis=='Z' else ('Z',x,z)
    choices,scores=selection(name)
    isbare=ordinary(kind)=='bare'
    if isbare:
        c=choices['XZ'.index(key)]
        proof=(chosen_match(name,key) if name in MATCH and not initial else read(SCAN/name/f'lr_{c}_{key}.json'))['proof']
        ce,se,h=bare.extension(s,check,stab,key)
        a,b=(se,ce) if key=='X' else (ce,se)
        assert proof['n']==ce.shape[1] and proof['k']==doc['k'] and proof['coverage_scope']=='full'
        assert proof['exact_distance']==proof['distance_lower_bound']==proof['distance_upper_bound']
        witness(ce,se,proof['witness'],proof['exact_distance'])
        if resolve:
            new=solve(a,b,key,timeout=5400)
            for field in ('matrix_sha256','n','k','exact_distance','coverage_scope','distance_lower_bound','distance_upper_bound'):
                assert new[field]==proof[field],(name,field)
    records=[]
    for t in (1,d):
        c,I=assemble(x,z,s,basis,t,.001,'standard',kind)
        stem=f'{kind}_{basis}_{t}'
        dem=c.detector_error_model()
        if isbare:
            r=bare.prove(c,I,check,stab,s,key,'input',solver=lambda *_:proof)
            idx=r['fault_witness'];r['d_circ']=r['distance']
        else:
            r=certify_dem(c,I,check,stab,doc['witnesses'][key][0])
            idx=r['witness']
        obs=audit_faults(dem,idx)
        assert r['d_circ']==len(idx)
        extra={'shared':q//2,'shared14':q//2,'flag9':q}.get(kind,0)
        assert c.num_qubits==s['total']+extra
        common=structure(dem)
        files={}
        for model in MODELS:
            if model=='si1000':
                c,i2=assemble(x,z,s,basis,t,.001,model,kind)
                dem=c.detector_error_model()
                assert I['blocks']==i2['blocks'] and I['flagmap']==i2['flagmap'] and np.array_equal(I['logical'],i2['logical'])
                assert common==structure(dem)
            files[model]=[record_file(folder/(stem+'_'+model+ext+'.gz'),str(obj),save) for ext,obj in [('.stim',c),('.dem',dem)]]
        records.append(dict(rounds=t,qubits=c.num_qubits,flags=c.num_qubits-q-len(x)-len(z),ticks=c.num_ticks,
            cx_layers=sum(o.name=='CX' for o in c),detectors=c.num_detectors,errors=dem.num_errors,obs=obs,projection=r,
            structure=common,files=files))
    assert len({v['projection']['d_circ'] for v in records})==1
    result=dict(name=name,basis=basis,kind=kind,sector=key,k=doc['k'],n=q,d=d,stim=stim.__version__,p=.001,models=list(MODELS),
                cx_choices=choices if isbare else None,lr_sector_distances=scores if isbare else None,
                d_circ=records[-1]['projection']['d_circ'],qubits=records[-1]['qubits'],memory=records)
    if isbare and name in MATCH and not initial:
        result.update(matching={k:chosen_match(name,k)['choice'] for k in 'XZ'},cx_choices=None)
    if save:put(path,result)
    else:assert read(path)==result,(name,kind,basis)
    print(name,kind,basis,result['d_circ'],result['qubits'],records[-1]['ticks'],round(time.monotonic()-start,2),flush=True)
    return result
def tasks(names):
    for name in names:
        for kind in (['bare','flag','shared'] if name not in PRIOR+['prior420'] else ['bare','flag']):
            for basis in 'XZ':yield name,kind,basis
def run_1(job):return one(*job)
def run(names,save=True,resolve=False,workers=4):
    jobs=[(*t,save,resolve) for t in tasks(names)]
    with ProcessPoolExecutor(workers) as pool:rows=list(pool.map(run_1,jobs))
    return rows
if __name__=='__main__':run(sys.argv[1:] or HEAD+PRIOR)
