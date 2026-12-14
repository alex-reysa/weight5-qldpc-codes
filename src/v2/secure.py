"""Recover several reducers with one status request, without resubmitting work."""
from retrieve import *
import re,os
def tag_of(scope):
    matches=[p.parent.name for p in ROOT.glob('*/scope.txt') if p.read_text().strip()==scope]
    assert len(matches)==1,(scope,matches)
    return matches[0]
def valid(tag):
    path=ROOT/tag
    try:
        trace=json.loads((path/'out/index.json').read_text())
        manifest=json.loads((path/'manifest.json').read_text())
        return trace['scope']==(path/'scope.txt').read_text().strip() and all((path/v['path']).exists() and (path/v['path']).stat().st_size==v['bytes'] for v in manifest['files'])
    except FileNotFoundError:return False
def secure(i):
    job=call('read',i,'--out','out/index.json','--lines',2)
    item=job['output']['lines']
    scope=re.search(r'"scope":\s*"(scope-[0-9]+)"',' '.join(item))[1]
    tag=tag_of(scope);d=ROOT/tag
    if valid(tag):return
    download(tag,i)
    assert valid(tag)
    m=json.loads((d/'manifest.json').read_text());tr=json.loads((d/'out/index.json').read_text())
    ok=sum(v['result']=='passed' for v in tr['entries'])
    with open('RESEARCH_LOG.md','a')as fp:
        print(f"\n- {tag} · {scope} reducer #{m['number']} {m['runId']} downloaded by manifest. Successful points {ok}/{len(tr['entries'])}. [Point runs]({d}/out/index.json) and [hashes]({d}/manifest.json).",file=fp)
    print('secured',tag,ok,len(tr['entries']),flush=True)
def status(known=(),collect=True):
    project()
    rows=call('list','--limit',50)['runs']
    active={r['number']:r for r in rows}
    for word in ('running','queued'):
        a=[r['number']for r in rows if r['state']==word]
        if a:print(word,len(a),'from',min(a),'to',max(a),flush=True)
    reducers={r['number']for r in rows if 'index.json'in r['command']}
    payments={json.loads(q.read_text())['number']for q in ROOT.glob('*/manifest.json') if valid(q.parent.name)}
    for i in sorted(reducers|set(known)):
        if i in payments:continue
        j=active.get(i)or call('read',i,'--lines',1)
        print(i,j['state'],j.get('result'),flush=True)
        if collect and j.get('result')=='passed':secure(i)
if __name__=='__main__':status([int(x)for x in sys.argv[1:]if x.isdigit()],'list'not in sys.argv)
