"""Replay two canceled Xiper points and join the complete projection screen."""
import cloud,watch,retrieve
from codes import *
S=OUT/'search/four_lower'
F=ROOT/'results/xiper_downloads'
D=F/'four_lower';TAG='four_patch';Y=F/TAG;P=S/'retry'
missing=[4,8]
def launch():
    cloud.project();cfg=read(D/'job.json')
    for name,h in cfg['files'].items():assert digest(name)==h
    data=(S/'points').read_text().splitlines()
    for j in missing:
        u=retrieve.call('read',720+j,'--lines',1)
        assert u['state']=='canceled'
        put(S/f'canceled-{720+j}.json',{k:u[k]for k in ('runId','number','state','result')})
    P.write_text(''.join(data[j]+'\n'for j in missing))
    assert [int(data[j].split()[0])for j in missing]==[21,25]
    cloud.start(TAG,list(cfg['files']),cfg['command'],P,16,90,reduce=cloud.zipped(['hits.txt','budget.txt']),memory=2)
    watch.fetch(TAG)
def assemble(save=False):
    a=read(D/'out/index.json')['entries'];b=read(Y/'out/index.json')['entries']
    assert len(a)==19 and len(b)==2
    assert [j for j,t in enumerate(a)if t['result']!='passed']==missing
    Z=F/'four_last'
    t=read(Z/'out/index.json')['entries']
    assert len(t)==1 and t[0]['result']=='passed'
    q=read(S/'canceled-790.json')
    assert q['number']==790 and q['state']=='canceled'
    hit,=[r for r in b if r['runId']==q['runId']and r['state']=='canceled']
    assert hit['point']==t[0]['point']==(S/'last').read_text().strip()
    assert int(hit['point'].split()[0])==21
    b[b.index(hit)]=t[0]
    for i,j in enumerate(missing):
        assert a[j]['runId']==read(S/f'canceled-{720+j}.json')['runId']
        assert a[j]['state']=='canceled'and b[i]['result']=='passed'and a[j]['point']==b[i]['point']
    p,q=read(D/'job.json'),read(Y/'job.json')
    assert p['files']==q['files'] and p['command']==q['command']
    last=read(Z/'job.json')
    assert last['command']==p['command'] and last['files']==p['files']
    for f in ('hits.txt','budget.txt'):
        raw=(D/'out'/f).read_bytes()+(Y/'out'/f).read_bytes()+(Z/'out'/f).read_bytes()
        if save:(S/f).write_bytes(raw)
        else:assert (S/f).read_bytes()==raw
    rows=[tuple(map(int,v.split()))for v in (S/'budget.txt').read_text().splitlines()]
    assert sorted((u[1],u[3])for u in rows)==[(L,j)for L in range(17,36)for j in range(4)]
if __name__=='__main__':
    if 'launch'in sys.argv:launch()
    else:assemble('save'in sys.argv)
