"""Run, and check completeness of, 64 partitions of each sector."""
from codes import *
from cloud import start,zipped
from exclude_worker import build
import time,collections
def job(doc):
    n=doc['n'];spec=doc['spec'];x,z,_=construct(spec)
    reps=orbit_reps(n,doc['symmetry_generators'],x,z)
    roots=np.random.default_rng(98137).permutation(reps).tolist()
    v=dict(name=doc['name'],n=n,k=doc['k'],digest=hashlib.sha256(x.tobytes()+z.tobytes()).hexdigest(),roots=None if n==len(reps) else roots,**doc['distances'])
    if spec['family']=='clean_tile':v.update(source=doc['audit']['source'],cut=spec['removed'])
    elif spec['family']=='cycle':v.update(L=spec['L'],a=spec['a'],b=spec['b'],e=spec['edges'])
    elif spec['family']=='rotated':v.update(rotated=spec['d'])
    elif spec['family']=='masked':v.update(mask=spec,L=spec['L'])
    elif spec['family']=='census':v.update(census=spec['id'])
    else:v.update(source=doc['name'])
    assert build(v)==(sparse(x),sparse(z));return v
def launch(tag,files):
    folder=OUT/'cert'/tag;folder.mkdir(exist_ok=True)
    (folder/'paths.json').write_text(json.dumps([str(p.relative_to(ROOT)) for p in files]))
    v=[job(read(f)) for f in files];f=folder/'ex_input.json';f.write_text(json.dumps(v,separators=(',',':')))
    return start(tag,[f,'src/v2/exclude_worker.py','src/v2/rotated.py'],'gcc -O3 -march=native -pthread -shared -fPIC src/exclude.c -o /tmp/ex.so; python3 /tmp/exclude_worker.py > "$XIPER_RUN_OUT/ex.jsonl"',minutes=100,reduce=zipped(['ex.jsonl']),memory=2)
def check(tag,update=False,source=None):
    folder=OUT/'cert'/tag;data=ROOT/'results/xiper_downloads'/tag
    paths=read(folder/'paths.json');jobs=read(folder/'ex_input.json')
    rows=list(map(json.loads,open(source or data/'out/ex.jsonl')))
    assert len(rows)==64*2*len(paths)==64*2*len(jobs)
    for p,v in zip(paths,jobs):
        doc=read(ROOT/p);assert v==job(doc)
        for key in 'XZ':
            g=[r for r in rows if r['name']==doc['name'] and r['key']==key]
            assert sorted(r['partition'] for r in g)==list(range(64))
            assert all(r['hash']==v['digest'] and r['parts']==64 and r['hit']==0 and r['cap']==v[key]-1 for r in g)
            count=sum(r['nodes'] for r in g)
            print(doc['name'],key,count,round(sum(r['seconds'] for r in g),3))
            b=doc['certification'][key]
            if 'nodes' in b:assert b['nodes']==count
            if update:b.update(excluded_through=v[key]-1,nodes=count,xiper=tag)
            else:assert (b['excluded_through'],b['nodes'],b['xiper'])==(v[key]-1,count,tag)
        if update:put(ROOT/p,doc)
if __name__=='__main__':
    if sys.argv[1]=='tiles' and len(sys.argv)==2:
        files=sorted((OUT/'companion').glob('tile*.json'));assert len(files)==7
        launch(sys.argv[1],files)
    else:check(sys.argv[1],'update' in sys.argv)
