"""Read the sixteen completed trial artifacts ahead of their queued reducer."""
from retrieve import *
from collections import Counter
d=ROOT/'endpoints'
def early():
    project()
    def get(i):
        dest=f'endpoints/points-audit/{i}'
        mf=ROOT/dest/'manifest.json';out=mf.parent/'out/trials.jsonl'
        if not(out.exists()and mf.exists()):download(dest,i,['trials.jsonl'])
        rec=json.loads(mf.read_text())
        assert rec['number']==i and rec['result']=='passed'
        assert hashlib.sha256(out.read_bytes()).hexdigest()==rec['files'][0]['sha256'].split(':')[-1]
        return out.read_bytes()
    with ThreadPoolExecutor(3) as p:
        text=b''.join(p.map(get,[i for i in range(799,815)if i not in (804,809)]))
    dest=d/'points-audit/trials.jsonl'
    dest.write_bytes(text)
    import endpoint_launch as e
    data=[v for i,v in enumerate(e.parts())if i not in [5,10]]
    want={(j,s,L,g)for group in data for j,L,V in group for s in [1,-1]for g in ([20]if L==20 else[21,20])}
    tasks=[];count=Counter()
    for i,v,L,g,a,c,dt,m in map(json.loads,dest.open()):
        want.remove((i,v,L,g));count[L,g,str(a)]+=1
        if a:tasks.append((i,v,g,40,18000))
    assert not want
    print('endpoint points',len(tasks),sorted(count.items()),flush=True)
    tasks.sort()
    if 'learn'in sys.argv:
        import endpoint_learn
        endpoint_learn.run(tasks,'surviving',3)
    return tasks
def check():
    path=d/'points-audit'
    index=json.loads((d/'out/index.json').read_text())
    assert {v['runId']for v in index['entries']if v['result']=='passed'}=={json.loads(p.read_text())['runId']for p in path.glob('*/manifest.json')}
    assert sorted((path/'trials.jsonl').read_bytes().splitlines())==sorted((d/'out/trials.jsonl').read_bytes().splitlines())
if __name__=='__main__':early()
