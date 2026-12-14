"""One project-local status snapshot or one deferred, fixed-design launch.
No persistent polling client is required. All job definitions are deterministic.
"""
from pathlib import Path
from collections import Counter
import sys,json
from secure import valid,secure,call,project,ROOT
import cloud
KNOWN=[852,876,877]
def status(check=(),collect=True):
    project()
    rows=call('list','--limit',50)['runs']
    current={v['number']:v for v in rows}
    print('recent',min(current),max(current),Counter(v['state']for v in rows),flush=True)
    reducers={i for i,r in current.items()if 'index.json'in r['command']}
    received={json.loads(f.read_text())['number'] for f in ROOT.glob('*/manifest.json')if valid(f.parent.name)}
    for i in sorted((reducers|set(check))-received):
        j=current.get(i) or call('read',i,'--lines',1)
        print(i,j['state'],j.get('result'),(j.get('wait')or {}).get('text','')[:100],flush=True)
        if collect and j['state']=='completed'and j['result']=='passed':secure(i)
    print('unfinished',sorted(d.parent.name for d in ROOT.glob('*/scope.txt')if d.read_text().strip().startswith('scope-')and not valid(d.parent.name)),flush=True)
def dispatch(tag,mem=4,minutes=190):
    import expanded as e,hybrid_mc as hc,marks_mc as a,pulse_mc as pm,fixed_bp
    from series import stage,MC
    project()
    if tag in e.BATCHES:engine=e.ENGINE;fn=e.rows
    elif tag in fixed_bp.TAGS:engine='bp64b';fn=lambda t:list(fixed_bp.campaign(t))
    else:
        src={k.TAG:k for k in [hc,a,pm]}[tag]
        engine=src.ENGINE;fn=src.rows
    if (ROOT/tag/'scope.txt').exists():
        print('already launched',tag);return
    if not valid(engine):raise SystemExit('waiting for '+engine)
    rid,cmd=stage.use(engine);pt=MC/tag/'points'
    assert json.load(open(pt.parent/'jobs.json'))==fn(tag)
    (MC/tag/'source.json').write_text(json.dumps(dict(bundle=engine,id=rid)))
    cloud.start(tag,[],cmd,pt,16,minutes,reduce=cloud.zipped(['env.jsonl','outcomes.jsonl']),memory=mem,extra=['--in',rid])
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='start':
        dispatch(sys.argv[2],*map(int,sys.argv[3:]))
    else:
        ids=[int(i)for i in sys.argv[1:]if i.isdigit()]
        status(ids,'list' not in sys.argv)
