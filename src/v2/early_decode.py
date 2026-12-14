"""Hash-check complete point outputs while the automatic reducer is waiting."""
from retrieve import *
from collections import Counter
import math

def headstart(tag,first):
    project();d=ROOT/tag;dest=d/'points-audit'
    job=json.loads((d/'job.json').read_text())
    assert job['cmd'][:5]==['xiper','run','--ref','main','--detach']
    pt=Path(job['cmd'][job['cmd'].index('--points')+1]);meta=pt.parent
    points=pt.read_text().splitlines();n=len(points)
    def worker(i):
        label=f'{tag}/points-audit/{i}'
        download(label,i)
        m=json.loads((ROOT/label/'manifest.json').read_text())
        assert m['state']=='completed' and m['result']=='passed'
    with ThreadPoolExecutor(3)as p:list(p.map(worker,range(first,first+n)))
    for file in ['env.jsonl','outcomes.jsonl']:
        (dest/file).write_bytes(b''.join((dest/str(i)/'out'/file).read_bytes() for i in range(first,first+n)))
    jobs=json.loads((meta/'jobs.json').read_text());runs=[]
    shots=0
    for row in map(json.loads,(dest/'outcomes.jsonl').open()):
        runs.append([row[k]for k in ['code','schedule','basis','model','p','rounds','shots','seed']])
        blob=base64.b64decode(row['failure_le'],validate=True)
        assert len(blob)*8==row['shots'] and int.from_bytes(blob,'little').bit_count()==row['failures']
        shots+=row['shots']
    assert sorted(jobs)==sorted(runs)
    print('verified split',tag,n,len(runs),shots)
def validate(tag):
    d=ROOT/tag;dest=d/'points-audit'
    if not dest.exists():return
    index=json.loads((d/'out/index.json').read_text())
    assert {v['runId']for v in index['entries']}=={json.loads(p.read_text())['runId']for p in dest.glob('*/manifest.json')}
    for file in ['env.jsonl','outcomes.jsonl']:
        assert sorted((dest/file).read_bytes().splitlines())==sorted((d/'out'/file).read_bytes().splitlines())
if __name__=='__main__':headstart(sys.argv[1],int(sys.argv[2]))
