"""Verify point artifacts while a reduction is in the Cloud queue."""
from retrieve import *
def early(tag,first):
    dest=ROOT/tag
    job=json.loads((dest/'job.json').read_text())
    n=int(job['cmd'][job['cmd'].index('--shards')+1]) if '--shards' in job['cmd'] else len(Path(job['cmd'][job['cmd'].index('--points')+1]).read_text().splitlines())
    d=dest/'points-audit'
    def f(i):
        label=f'{tag}/points-audit/{i}'
        loc=ROOT/label;mf=loc/'manifest.json'
        old=json.loads(mf.read_text())if mf.is_file()else {}
        if not old or not all((loc/entry['path']).exists() and hashlib.sha256((loc/entry['path']).read_bytes()).hexdigest()==entry['sha256'].split(':')[-1] for entry in old['files']):
            download(label,i,['hits.txt','budget.txt'])
        m=json.loads(mf.read_text())
        assert m['result']=='passed' and m['state']=='completed'
    with ThreadPoolExecutor(4)as pool:list(pool.map(f,range(first,first+n)))
    (dest/'out').mkdir(exist_ok=True)
    for file in ('budget.txt','hits.txt'):
        parts=[(d/str(i)/'out'/file).read_bytes() for i in range(first,first+n)]
        total=b''.join(parts)
        (d/file).write_bytes(total)
        t=dest/'out'/file
        if not t.exists():t.write_bytes(total)
        else:assert sorted(t.read_bytes().splitlines())==sorted(total.splitlines())
def validate(tag):
    dest=ROOT/tag;d=dest/'points-audit'
    trace=json.loads((dest/'out/index.json').read_text())
    assert {v['runId'] for v in trace['entries']}=={json.loads(q.read_text())['runId']for q in d.glob('*/manifest.json')}
    for file in ('hits.txt','budget.txt'):
        assert sorted((dest/'out'/file).read_bytes().splitlines())==sorted((d/file).read_bytes().splitlines())
if __name__=='__main__':early(sys.argv[1],int(sys.argv[2]))
