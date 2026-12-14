"""Rebuild routed circuits and validate the nearest-neighbor scheduling certificate."""
from route import *
import physical
from bench import surface

def checks(row,cycles,shots):
    n=row['failures']
    assert 0<=n<=shots and row['shots']==shots and row['rounds']==cycles
    assert row['p_block']==n/shots and row['wilson95']==interval(n,shots)
    assert row['basis'] in ('X','Z') and 0<=row['osd']<=shots

def verify():
    folder=OUT/'routing'
    for b in 'XZ':
        record=json.loads((folder/f'physical_{b}.json').read_text())
        actual=physical.test('clean20',b,store=False)
        assert abs(actual.pop('max_abs_error')-record.pop('max_abs_error'))<1e-11
        assert actual==record
    ds={'clean12':13,'clean13':14,'clean14':16,'clean15':18,'clean20':19}
    expected={(f,b,p) for f in ds for b in 'XZ' for p in (.0006,.0008,.001)}
    for row in map(json.loads,open(OUT/'routed.jsonl')):
        f,b,p=(row[u] for u in ('code','basis','p'))
        expected.remove((f,b,p))
        checks(row,1,128)
        spec=json.load(open(folder/(NAMES[f]+'.json')))
        assert all(spec[k]==row[k] for k in ('swaps','physical_sites','physical_ticks'))
        assert row['proof']['d_circ']==ds[f]
        if p!=.0008:continue
        x,z,s=instance(f);doc=json.load(open(OUT/(NAMES[f]+'.json')))
        land=layout(doc,x,z,s)
        c,info=memory(x,z,s,b,1,p,'si1000')
        ref,plan=apply(c,land,p,True)
        assert json.loads(json.dumps(plan))==spec
        saved=stim.Circuit.from_file(str(folder/(NAMES[f]+'_'+b+'.stim')))
        assert str(saved)==str(ref)
        H,S,a=(x,z,'Z') if b=='X' else (z,x,'X')
        assert certify_dem(ref,info,H,S,doc['witnesses'][a][0])==row['proof']
    assert not expected
    expected={(d,b) for d in ds.values() for b in 'XZ'}
    for row in map(json.loads,open(OUT/'routed_surface.jsonl')):
        d=row['rounds'];b=row['basis'];expected.remove((d,b))
        assert row['code']=='rot'+str(d) and row['model']=='si1000' and row['p']==.0008
        checks(row,d,1152)
        assert len(surface(d,b,.0008,'si1000',d).shortest_graphlike_error())==d
    assert not expected
    print('Verified routing, physical circuits, equivalent DEMs and rotated controls.',flush=True)

def repeated():
    expected={(f,b) for f in ['clean12','clean13','clean14','clean15','clean20'] for b in 'XZ'}
    for row in map(json.loads,open(OUT/'routed_repeated.jsonl')):
        f,b=row['code'],row['basis'];expected.remove((f,b))
        doc=json.load(open(OUT/(NAMES[f]+'.json')));d=doc['d']
        assert row['p']==.0008
        checks(row,d,8)
        x,z,s=instance(f);land=layout(doc,x,z,s)
        c,info=memory(x,z,s,b,d,.0008,'si1000')
        ref,plan=apply(c,land,.0008)
        assert all(plan[k]==row[k] for k in ('swaps','physical_sites','physical_ticks'))
        H,S,a=(x,z,'Z') if b=='X' else (z,x,'X')
        assert certify_dem(ref,info,H,S,doc['witnesses'][a][0])==row['proof']
    assert not expected
    print('Verified repeated routed memories and their actual fault witnesses.',flush=True)
if __name__=='__main__':verify()
