"""Document an incomplete stage without using a partial source for science."""
from retrieve import *
from codes import put,read,digest
def stored(tag,i,save):
    path=ROOT/tag/f'trace_{i}.json'
    if save:
        v=call('read',i,'--lines',1)
        assert v['state'] in ('completed','canceled','failed')
        doc={k:v.get(k)for k in ('number','runId','state','result','how','said','subject')}
        put(path,doc)
    v=read(path)
    assert v['number']==i and v['runId'].startswith('run-')
    return v
def initial(tag,first,miss,save):
    d=ROOT/tag
    pts=(d/'points').read_text().splitlines()
    def get(q):
        j,p=q
        rec=stored(tag,first+j,save)
        if j in miss:
            assert rec['state']=='canceled' and rec['result']is None
        else:
            name=tag+'/points-audit/'+str(first+j)
            if save:download(name,first+j)
            m=read(ROOT/name/'manifest.json')
            assert m['runId']==rec['runId'] and m['result']==rec['result']=='passed'
            t,z=p.split()
            f=ROOT/name/'out'/('part-'+t)
            assert digest(f)==m['files'][0]['sha256'].split(':')[-1]
            assert f.read_text()==z
        return rec
    with ThreadPoolExecutor(2)as pool:return list(pool.map(get,enumerate(pts)))
def verify(tag,save=False):
    d=ROOT/tag;t=ROOT/(tag+'2')
    first,miss={'bp_marks':(831,[2]),'bp_pulse':(870,[0])}[tag]
    rid=913 if tag=='bp_marks' else int((d/'reducer.txt').read_text())
    recs=initial(tag,first,miss,False)
    end=stored(tag,rid,save)
    assert end['result']=='failed'or end['state']=='canceled'
    for file in ['points','manifest-input.json','bundle.sh']:assert digest(d/file)==digest(t/file)
    return recs,end
if __name__=='__main__':
    project()
    tag='bp_pulse' if 'pulse' in sys.argv else 'bp_marks'
    if 'points'in sys.argv:initial(tag,*((870,[0]) if tag=='bp_pulse' else (831,[2])),True)
    else:print(verify(tag,'save'in sys.argv)[1]['state'])
