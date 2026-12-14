"""Recover a canceled Xiper reducer on its original, immutable collection.
The original failed ID and the replacement ID are both retained.
"""
from cloud import start,project,ROOT
from retrieve import call,download
from codes import read,put,digest,OUT
from pathlib import Path
import sys,json,shutil
def config(tag):
    d=ROOT/tag
    name=(d/'scope.txt').read_text().strip()
    assert name.startswith('scope-')
    cmd=read(d/'job.json')['cmd']
    assert cmd[:5]==['xiper','run','--ref','main','--detach']
    return d,name,cmd[cmd.index('--reduce')+1]
def launch(tag,number,worker):
    project()
    d,name,command=config(tag)
    x=call('read',number,'--lines',1)
    assert x['state']=='canceled' and x['checks'][0]['label']==command and x['number']==number
    rec={k:x.get(k)for k in ('runId','number','state','result','how','said','checks')}
    rec.update(tag=tag,worker=worker,collection=name)
    dest=OUT/'recovery'/tag
    dest.mkdir(exist_ok=True,parents=True)
    put(dest/(worker+'.reducer'),rec)
    # An earlier lookup used a calibration index. Retain it separately.
    if tag=='cs_hi' and (d/'manifest.json').exists() and read(d/'manifest.json')['number']==541:
        for f in ('manifest.json','out/index.json'):
            assert digest(d/f)==digest(ROOT/'csbench'/f)
            (d/f).rename(dest/('old_'+Path(f).name))
    return start(worker,[],command,None,16,15,threads=1,memory=1,extra=['--collection',name])
def retries(tag):
    return [read(f)for f in sorted((OUT/'recovery'/tag).glob('*.reducer')) if (ROOT/f.stem/'scope.txt').exists()]
def verify(tag,save=False):
    from stats import checkfiles
    d,name,command=config(tag);history=retries(tag)
    assert history
    for z in history:
        assert z['tag']==tag and z['collection']==name and z['checks'][0]['label']==command and z['state']=='canceled'
        w=ROOT/z['worker'];c=read(w/'job.json')
        assert c['command']==command
        assert c['cmd'][c['cmd'].index('--collection')+1]==name
    assert len(history)==1
    if save:download(z['worker'],(w/'scope.txt').read_text().strip())
    checkfiles(z['worker'])
    assert read(w/'out/index.json')['scope']==name
    for t in [w/'manifest.json',*(w/'out').iterdir()]:
        u=d/t.relative_to(w)
        if save:
            u.parent.mkdir(exist_ok=True,parents=True)
            if not u.exists():shutil.copyfile(t,u)
        assert digest(t)==digest(u)
    return history
if __name__=='__main__':
    if sys.argv[1]=='launch':launch(sys.argv[2],int(sys.argv[3]),sys.argv[4])
    else:verify(sys.argv[1],'save'in sys.argv)
