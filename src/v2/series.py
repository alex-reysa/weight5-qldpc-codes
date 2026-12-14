"""Federated full-memory experiment design, seeds, points and launch records."""
from circuit_archive import *
import stage,cloud,base64,zlib,random
MC=OUT/'mc'
PGRID=[.0008,.001,.0015,.002,.003,.004,.005]
def panel(head,prior,rotate):
    return [(n,s) for n in head for s in ('bare','shared','flag')]+[(n,s) for n in prior for s in ('bare','flag')]+[(f'rot{d}','rot') for d in rotate]
def examples(names):
    conf={}
    for name in names:
        doc,x,z,s=compile_schedule(name,'bare')
        spec=doc['spec'];a=dict(k=doc['k'],d=doc['d'],choice=selection(name)[0],hash=hashlib.sha256(x.tobytes()+z.tobytes()).hexdigest())
        if spec['family']=='census':a.update(archive=spec['id'])
        elif spec['family']=='cycle':a.update(cycle=spec)
        elif (ROOT/'results'/(name+'.json')).exists():a.update(file=name)
        else:a.update(doc={k:doc[k] for k in ['n','hx','hz']})
        if name in MATCH:a.update(matching={k:chosen_match(name,k)['choice'] for k in 'XZ'})
        conf[name]=a
    return conf
def prepare(tag,names):
    path=MC/tag;path.mkdir(exist_ok=True)
    ex=path/'examples.json'
    ex.write_text(json.dumps(examples(names),separators=(',',':')))
    files=[Path('src/v2')/v for v in ('mc_worker.py','packed_bp.c','decoder_fast.py','schedules.py','venv.sh')]+[ex]
    cmd='gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/packed_bp.c -o /tmp/bp.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/mc_worker.py'
    return stage.stage(tag,files,cmd)
def seed(tag,*fields):
    return int(hashlib.sha256(json.dumps([tag,*fields],separators=(',',':')).encode()).hexdigest()[:15],16)
def jobs(tag,variants,shots,rep=0):
    for name,mode in variants:
        d=int(name[3:]) if mode=='rot' else load_doc(name)['d']
        for b in 'XZ':
            for noise in MODELS:
                for p in PGRID:
                    n=shots(name,mode,d,b,noise,p)
                    if n:
                        assert n%4==0
                        a=[name,mode,b,noise,p,d]
                        yield a+[n,seed(tag,*a,rep)]
def points(tag,rows,points=16):
    folder=MC/tag;folder.mkdir(exist_ok=True)
    (folder/'jobs.json').write_text(json.dumps(rows))
    bags=[[] for _ in range(points)];load=[0]*points
    def cost(v):
        name,s,b,model,p,d,n,seed=v
        return (1.0+n*{'rot':.00085,'bare':.00265,'flag':.0043,'shared':.0043,'bare7':.0024,'full21':.003,'seven21':.003,'full22':.003,'flag9':.0047,'selective10':.004,'free7':.00265,'cycle11':.004,'recycled16':.006,'shared14':.0058}[s])*(d/18)**2.35*(.9+50*p)*(1.17 if model=='si1000' else 1.0)
    for v in sorted(rows,key=lambda v:-cost(v)):
        i=load.index(min(load));load[i]+=cost(v);bags[i].append(v)
    ps=[base64.b64encode(zlib.compress(json.dumps([i,bag],separators=(',',':')).encode(),9)) for i,bag in enumerate(bags)]
    print(tag,len(rows),sum(t[-2] for t in rows),len(bags),round(max(load),2),max(map(len,ps)),flush=True)
    assert max(map(len,ps))<=3900
    file=folder/'points';file.write_bytes(b'\n'.join(ps)+b'\n')
    return file
def launch(tag,bundle,rows,minutes=90,parts=16,mem=4):
    rid,cmd=stage.use(bundle);pt=points(tag,rows,parts)
    (MC/tag/'source.json').write_text(json.dumps(dict(bundle=bundle,id=rid)))
    cloud.start(tag,[],cmd,pt,16,minutes,reduce=cloud.zipped(['env.jsonl','outcomes.jsonl']),memory=mem,extra=['--in',rid])
    stage.fetch(tag)
def grid():return panel(HEAD,[p for p in PRIOR if p!="prior264"],[12,14,15,16,18,20])
if __name__=='__main__':
    if sys.argv[1]=='stage':prepare('bp64',HEAD+[p for p in PRIOR if p!='prior264'])
    if sys.argv[1]=='pilot':
        rows=list(jobs('curves1',grid(),lambda n,s,*args:8192 if s=='rot' else 4096))
        launch('curves1','bp64',rows)
