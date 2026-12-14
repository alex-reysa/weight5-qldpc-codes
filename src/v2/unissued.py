"""Point-one checkout failures that terminated dispatch before a later point ran.

For each verified terminal scope the ledger lists its single real run.
Keep the original input strings for its unissued tail separately. Never
assign a fabricated run ID or treat a missing measurement as a success.
"""
from codes import ROOT,OUT,read,put,digest
import json,zlib,base64,sys
from hashlib import sha256
import resume_points as rp
from retrieve import project,call
D=rp.D
R=rp.R
CASES={'timing_hi_retry2':('timing_hi','scope-73',1013,[1013,1019,1020,1022]),
       'residue_retry':('residue','scope-75',1017,[1017,1023])}
def plain(tag):
    return zlib.decompress((D/tag/'source.z').read_bytes()).decode()
def points(tag):
    return rp.pointfile(read(D/tag/'job.json')['cmd']).read_text().splitlines()
def document():
    project()
    recent=call('list','--limit',50)['runs']
    ids=[r['number'] for r in recent if r['number']>=1013]
    assert set(ids)>=set(range(1013,1041))
    for name,(base,scope,first,nums)in CASES.items():
        rows=[]
        for item in recent:
            i=item['number']
            if i<first or i>1040:continue
            cur=dict(number=i,runId=item['runId'],prefix=item['command'])
            if plain(name).startswith(cur['prefix']):
                v=call('read',i,'--lines',1)
                text=v['checks'][0]['label']
                assert text.startswith(cur['prefix']) and v['runId']==cur['runId']
                cur.update(command_sha256=sha256(text.encode()).hexdigest())
                if i==first:
                    assert not v['log']['lines'] and v['state']=='canceled'
            rows.append(cur)
        msg=(ROOT/'results/runs/paper-review'/(scope+'.txt')).read_text()
        out=dict(scope=scope,terminal_message=msg,first=first,checked_through=1040,
                 snapshot=sorted(rows,key=lambda r:r['number']),base=base,
                 tail=[sha256(p.encode()).hexdigest() for p in points(name)[1:]])
        put(R/name/'unissued.trace',out)
        verify(name)
        print(name,indices(name),flush=True)

def indices(tag):
    base=CASES[tag][0]
    rows=points(base)
    return [rows.index(v) for v in points(tag)[1:]]

def verify(tag):
    base,scope,first,nums=CASES[tag]
    x=D/tag
    assert not (x/'out/index.json').exists()
    src=plain(tag);a=read(R/tag/'unissued.trace')
    assert src==plain(base)
    assert a['scope']==scope==(x/'scope.txt').read_text().strip()
    assert a['base']==base and a['first']==first and a['checked_through']==1040
    txt='Its clean checkout failed at its baseline step: Taking the checkpoint did not finish within 60 seconds..'
    assert a['terminal_message'].strip()=='xiper: Point 1: '+txt
    pts=points(tag)
    assert a['tail']==[sha256(v.encode()).hexdigest() for v in pts[1:]]
    assert len(set(pts))==len(pts)>1
    check=[]
    for i,row in zip(range(first,1041),a['snapshot'],strict=True):
        assert row['number']==i and row['runId'].startswith('run-')
        if src.startswith(row['prefix']):
            if row['command_sha256']==sha256(src.encode()).hexdigest():check.append(i)
    assert check==nums,check
    one,=rp.metadata(tag)
    v,=one['lost']
    assert v['index']==0 and v['state']=='canceled'and v['result']is None and txt in v['said']
    assert v['number']==first and v['runId']==a['snapshot'][0]['runId']
    assert points(one['retry'])==pts[:1]
    return dict(scope=scope,entries=[dict(v,point=pts[0],outputs='none')])

def collect(tag,files,save):
    """Join the preexisting retry of point one and exact tail from close2."""
    import coarse_audit
    assert set(files)=={'outcomes.jsonl','env.jsonl'}
    base=CASES[tag][0]
    verify(tag)
    head,=rp.metadata(tag)
    left,info=rp.collect(head['retry'],files,save)
    right,rest=coarse_audit.take('close2',base)
    rows=info['entries'][:]
    tail=set(indices(tag))
    rows+=[v for v in rest['entries'] if v['index'] in tail]
    assert [r['point']for r in rows]==points(tag)
    assert all(r['state']=='completed' and r['result']=='passed'for r in rows)
    seeds={j[-1] for p in points(tag)[1:]for j in json.loads(zlib.decompress(base64.b64decode(p)))[1]}
    dest=R/tag/'merged'
    if save:dest.mkdir(exist_ok=True)
    for f in files:
        k,eligible=('point',tail) if f=='env.jsonl' else ('seed',seeds)
        lines=[line for line in (right/f).read_bytes().splitlines(True) if json.loads(line)[k]in eligible]
        assert len(lines)==len(eligible)==len({json.loads(line)[k] for line in lines})
        data=(left/f).read_bytes()+b''.join(lines)
        if save:(dest/f).write_bytes(data)
        assert (dest/f).read_bytes()==data
    return dest,dict(scope=CASES[tag][1],entries=rows)
if __name__=='__main__':
    if 'save'in sys.argv:document()
    else:
        for tag in CASES:verify(tag);print(tag,indices(tag))
