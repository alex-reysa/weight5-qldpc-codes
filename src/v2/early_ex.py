"""Check secured independent shards while a reducer is still queued."""
from ex_cloud import *
from retrieve import download,call
from concurrent.futures import ThreadPoolExecutor
import zlib
def early(tag,first):
    raw=ROOT/'results/xiper_downloads'/tag
    msg=zlib.decompress((raw/'source.z').read_bytes()).decode()
    nums=set(range(first,first+16));dest=raw/'points-audit'
    def f(i):
        name=tag+'/points-audit/'+str(i)
        download(name,i,['ex.jsonl'])
        man=read(dest/str(i)/'manifest.json')
        assert man['state']=='completed' and man['result']=='passed'
        return (dest/str(i)/'out/ex.jsonl').read_bytes()
    with ThreadPoolExecutor(4) as pool:
        buf=b''.join(pool.map(f,sorted(nums)))
    p=dest/'union.jsonl';p.write_bytes(buf)
    check(tag,True,p)
def validate(tag):
    base=ROOT/'results/xiper_downloads'/tag
    trace=read(base/'out/index.json')
    d=base/'points-audit'
    assert {v['runId'] for v in trace['entries']}=={read(q)['runId']for q in d.glob('*/manifest.json')}
    assert sorted((base/'out/ex.jsonl').read_bytes().splitlines())==sorted((d/'union.jsonl').read_bytes().splitlines())
if __name__=='__main__':early(sys.argv[1],int(sys.argv[2]))
