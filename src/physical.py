"""Independently expand a routed cycle into physical nearest-neighbor Stim gates."""
from route import *
from circuits import bulk
from circuits import events
import gzip,hashlib

def expand(original,route,p):
    land=route['layout'];ht,wd=land['shape']
    def index(pos):return pos[0]*wd+pos[1]
    home=list(map(index,land['home']));sites=set(range(ht*wd))
    blank=sorted(sites-set(home))
    program=stim.Circuit()
    for q in range(ht*wd):program.append('QUBIT_COORDS',[q],divmod(q,wd))
    which=iter(route['order']);skip=mr=False
    for op in original:
        if op.name=='CX':
            layer=route['layers'][next(which)]
            qs=tuple(v.value for v in op.targets_copy())
            validate_layer(land,layer,qs)
            sw=defaultdict(list);cx=defaultdict(list)
            for off,a,b,forward,points in layer['routes']:
                path=list(map(index,points));k=len(path)-1
                for j,(u,v) in enumerate(zip(path,path[1:])):
                    sw[off+j].extend([u,v]);sw[off+2*k-j].extend([u,v])
                coords=[path[-1],home[b]]
                cx[off+k].extend(coords if forward else coords[::-1])
            for i in range(layer['ticks']):
                for gate,items,rate in [('SWAP',sw[i],1.5*p),('CX',cx[i],p)]:
                    if items:
                        bulk(program,gate,items);bulk(program,'DEPOLARIZE2',items,rate)
                busy=sw[i]+cx[i]
                assert len(set(busy))==len(busy)
                bulk(program,'DEPOLARIZE1',sorted(sites-set(busy)),p/10)
                program.append('TICK')
            skip=True
        elif op.name=='TICK':
            if not skip:
                bulk(program,'DEPOLARIZE1',blank,p/10)
                if mr:bulk(program,'DEPOLARIZE1',blank,2*p)
                program.append('TICK')
            skip=mr=False
        elif skip:
            assert op.name in ('DEPOLARIZE1','DEPOLARIZE2')
        elif op.name in ('DETECTOR','OBSERVABLE_INCLUDE'):program.append(op)
        else:
            mr|=op.name in ('RX','R','MX','M')
            bulk(program,op.name,[home[v.value] for v in op.targets_copy()],*op.gate_args_copy())
    assert next(which,None) is None
    assert program.num_qubits==ht*wd and program.num_ticks==route['physical_ticks']
    return program

def compare(a,b):
    def kernels(c):
        d={}
        for ds,ls,p in events(c.detector_error_model()):
            key=(tuple(sorted(ds)),tuple(sorted(ls)))
            assert key not in d
            d[key]=p
        return d
    x=kernels(a);y=kernels(b)
    assert x.keys()==y.keys(),(len(x),len(y))
    err=max(abs(v-y[k]) for k,v in x.items())
    assert err<1e-10,err
    return len(x),err

def test(f,b,store=True):
    t=time.monotonic();p=.0008
    x,z,s=instance(f)
    c,_=memory(x,z,s,b,1,p,'si1000')
    folder=OUT/'routing'
    spec=json.loads((folder/(NAMES[f]+'.json')).read_text())
    ref,plan=apply(c,spec['layout'],p,True)
    assert json.loads(json.dumps(plan))==spec
    path=folder/(NAMES[f]+'_'+b+'_nearest.stim.gz')
    if store:
        physical=expand(c,spec,p)
        data=str(physical).encode()
        path.write_bytes(gzip.compress(data,compresslevel=3,mtime=0))
    else:
        data=gzip.decompress(path.read_bytes())
        physical=stim.Circuit(data.decode())
        assert str(expand(c,spec,p))==str(physical)
    count,err=compare(physical,ref)
    result=dict(code=f,basis=b,mechanisms=count,max_abs_error=err,sha256=hashlib.sha256(data).hexdigest())
    if store:print(result,time.monotonic()-t,flush=True)
    return result
if __name__=='__main__':
    for b in 'XZ':
        data=test('clean20',b)
        (OUT/'routing'/('physical_'+b+'.json')).write_text(json.dumps(data))
