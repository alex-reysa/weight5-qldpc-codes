"""Bind the new 216-qubit distance-17 point to its actual enumeration row."""
from four_early import *
from cubic_upper import support
from collections import Counter
from verify_static import invariant
NAME='qc_216_4_17'
def take(save=False,reducer=True):
    entries=read(DI/'point-721.json')
    found=[x for x in entries if x.get('eligible')]
    assert len(found)==1 and len(entries)==46
    raw=[x['row']for x in entries]
    assert raw==read_part_local(721)
    if reducer:
        bucket=[list(map(int,l.split())) for l in open(ROOT/'results/xiper_downloads/four_lower/out/hits.txt') if l.startswith('7 18 ')]
        assert sorted(raw)==sorted(bucket)
    for rec in entries:
        n,L,g,th,bound,*h=rec['row']
        assert n==7 and L==18 and g==bound==17
        sp=instance('a6_5',L,h)
        if not rec.get('eligible'):
            x,z,_=construct(sp)
            assert len(rec['word'])<g
            support(*( (z,x)if rec['sector']=='X'else (x,z) ),rec['word'])
        else:assert rec['spec']==sp
    doc=read(DI/(NAME+'.json'))
    assert doc['spec']==found[0]['spec']and doc['n']==216 and doc['k']==4 and doc['distances']==dict(X=17,Z=17)
    invariant(doc)
    row=found[0]['row']
    data=dict(spec=doc['spec'],origin=row,n=216,k=4,label='parallel_a6_5',bound=17,goal=17)
    doc.pop('search')
    doc['provenance']=dict(search='four_lower-exact',selected=data)
    trace=dict(index=raw.index(row),n=216,k=4,input=data,ds=[17,17],goal=17,Qcap=doc['Q'])
    log=OUT/'search/four_lower-exact.jsonl';code=OUT/'codes'/(NAME+'.json')
    if save:
        log.write_text(json.dumps(trace)+'\n')
        put(code,doc)
    assert json.loads(log.read_text())==trace and read(code)==doc
    print('PASS 216,4,17 and',len(entries)-1,'short operators',flush=True)
def read_part_local(i):
    return [list(map(int,s.split()))for s in (DI/f'point-{i}.txt').read_text().splitlines()]
if __name__=='__main__':take('save'in sys.argv,'trial'not in sys.argv)
