"""Attach failed point receipts to the second coarse batch without submitting jobs."""
from resume_points import D, R, OUT, pointfile, read, put, project, lost, call, incomplete
from coarse import lines, get, engine
import sys, zlib, base64, json

def assign(tag,numbers,write=False):
    project()
    assert not (D/'close2/scope.txt').exists()
    source=D/tag
    origin=tag.split('_retry')[0]
    cmd=read(source/'job.json')['cmd']
    src=zlib.decompress((source/'source.z').read_bytes()).decode()
    assert (D/origin/'source.z').read_bytes()==(source/'source.z').read_bytes()
    assert cmd[cmd.index('--in')+1]==read(D/engine(origin)/'manifest.json')['runId']
    trials=pointfile(cmd).read_text().splitlines()
    if (source/'out/index.json').is_file():
        index=read(source/'out/index.json')['entries']
        assert [v['point'] for v in index]==trials
    else:index=None
    records=[]
    for j,number in numbers:
        u=call('read',number,'--lines',1)
        assert u['number']==number and u['checks'][0]['label']==src and incomplete(u)
        if index is not None:
            assert index[j]['runId']==u['runId'] and incomplete(index[j])
        r=lost((j,number))
        i,rows=json.loads(zlib.decompress(base64.b64decode(trials[j])))
        assert trials[j]==lines(origin)[i] and rows==get(origin,i)
        records.append((i,r))
        print(tag,j,number,origin,i,len(rows),sum(v[-2]for v in rows),r['said'][:115],flush=True)
    assert records
    desc=dict(original=tag,retry='close2',coarse=origin,
              points=[i for i,r in records],lost=[r for i,r in records])
    dest=R/tag/'close2.json'
    if dest.exists():
        old=read(dest)
        assert all(v in desc['lost']for v in old['lost'])
    if write:put(dest,desc)
    return desc

if __name__=='__main__':
    assign(sys.argv[1],[tuple(map(int,v.split(','))) for v in sys.argv[2:]if ','in v],'save'in sys.argv)
