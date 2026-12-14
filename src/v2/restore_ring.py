"""Recover the single point lost to executor failure during scope 34."""
from cloud import *
from retrieve import download
D=ROOT/'ringB'
S=Path('results/v2/search/ringB')
TAG='ringB_patch'
def load(p):return json.loads(p.read_text())
def restore():
    project()
    missing=load(D/'points-audit/missing.json')
    assert missing==[1] and load(D/'points-audit/524/canceled.json')['state']=='canceled'
    j=load(D/'job.json')
    for p,h in j['files'].items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
    x=(S/'points').read_text().splitlines()[missing[0]]
    cmd='export XIPER_POINT='+shlex.quote(x)+'; '+j['command']
    assert len(payload(j['files'],cmd))<8192
    return start(TAG,list(j['files']),cmd,points=0,width=1,minutes=40,threads=4,memory=1)
def get():
    p=ROOT/TAG
    rid=(p/'scope.txt').read_text().strip()
    download(TAG,rid)
    assert load(p/'manifest.json')['result']=='passed'
    assemble(True,False)
def assemble(save=False,final=True):
    missing=load(D/'points-audit/missing.json')
    assert missing==[1]
    a=D/'points-audit';x=(S/'points').read_text().splitlines()
    restored=ROOT/TAG
    cfg=load(restored/'job.json')
    assert cfg['command']=='export XIPER_POINT='+shlex.quote(x[1])+'; '+load(D/'job.json')['command']
    assert cfg['files']==load(D/'job.json')['files']
    ordered=[]
    for i in range(17):
        f=a/str(523+i)
        if i==1:continue
        assert load(f/'manifest.json')['result']=='passed'
        ordered.append(f)
    if final:
        trace=load(D/'out/index.json')
        bad=load(a/'524/canceled.json')
        assert bad['runId']==trace['entries'][1]['runId'] and trace['entries'][1]['state']=='canceled'
        assert [r['point']for r in trace['entries']]==x
        assert {r['runId']for r in trace['entries']if r['result']=='passed'}=={load(f/'manifest.json')['runId'] for f in ordered}
    for name in ('budget.txt','hits.txt'):
        parts=[(f/'out'/name).read_bytes() for f in ordered]
        if final:assert sorted(b''.join(parts).splitlines())==sorted((D/'out'/name).read_bytes().splitlines())
        parts.insert(1,(restored/'out'/name).read_bytes())
        contents=b''.join(parts)
        if save:(S/name).write_bytes(contents)
        else:assert (S/name).read_bytes()==contents
if __name__=='__main__':
    if 'restore'in sys.argv:restore()
    elif 'get'in sys.argv:get()
    else:assemble()
