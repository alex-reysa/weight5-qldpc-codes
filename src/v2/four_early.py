"""Inspect the earliest four-logical candidates pending their reduction."""
from retrieve import project,call
from four_lower import *
from audit_parallel import instance
from codes import *
from concurrent.futures import ThreadPoolExecutor
import collections
DI=OUT/'search/four'
def read_part(i):
    file=DI/f'point-{i}.txt'
    if not file.exists():
        m=call('outputs',i,'out');assert m['result']=='passed'
        f=next(x for x in m['files']if x['path']=='out/hits.txt')
        if f['bytes']:
            chunks=[];pos=1
            while True:
                d=call('read',i,'--out','out/hits.txt','--from-line',pos,'--lines',400)['output']
                assert d['fromLine']==pos and d['toLine']>=pos
                chunks.extend(d['lines']);pos=d['toLine']+1
                if len(('\n'.join(chunks)+'\n').encode())>=f['bytes']:break
            body=('\n'.join(chunks)+'\n').encode()
        else:body=b''
        assert hashlib.sha256(body).hexdigest()==f['sha256'].split(':')[-1]
        file.write_bytes(body)
    return [list(map(int,k.split()))for k in file.read_text().splitlines()]
def test(row):
    n,L,g,th,b,*h=row
    u=instance('a6_5',L,h);x,z,_=construct(u)
    for key,c,s in sectors(x,z):
        o=solve(x,z,key)
        if o['exact_distance']<g:
            return dict(row=row,sector=key,word=o['witness'])
    return dict(row=row,spec=u,eligible=True)
if __name__=='__main__':
    project()
    with ThreadPoolExecutor(3)as pool:
        for i,rows in zip(sys.argv[1:],pool.map(read_part,sys.argv[1:])):
            print('part',i,len(rows),flush=True)
            out=list(pool.map(test,rows))
            put(DI/f'point-{i}.json',out)
            print(collections.Counter(len(e.get('word',[]))for e in out),flush=True)
