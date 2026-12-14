import os,json,subprocess,base64,zlib,hashlib
from pathlib import Path
def sha(b):return hashlib.sha256(b).hexdigest()
def compact(row):return json.dumps(row,separators=(',',':')).encode()
def point(tag,profiles,tape):
    a=[]
    for b in tape:
        w,r=divmod(b,8)
        w,n=divmod(w,64)
        w,p=divmod(w,7)
        w,m=divmod(w,2)
        i,k=divmod(w,2)
        name,s,d=profiles[i]
        q=[name,s,'XZ'[k],['standard','si1000'][m],[.0008,.001,.0015,.002,.003,.004,.005][p],d]
        a.append(q+[4096*n,int(sha(compact([tag,*q,r]))[:15],16)])
    return a
def verify(v):
    h=hashlib.sha256()
    for group in v['shards']:
        for tag,i,j,data in group:h.update(compact([tag,i,j,point(tag,v['profiles'],data)]))
    return h.hexdigest()
def execute(v,shard):
    assert verify(v)==v['check']
    dest=Path(os.environ['XIPER_RUN_OUT'])
    if v['ex']:
        subprocess.run('gcc -O3 -march=native -pthread -shared -fPIC src/exclude.c -o /tmp/ex.so',shell=True,check=True)
        with (dest/'ex.jsonl').open('w') as out:
            for part in (shard,shard+8):
                e=dict(os.environ,XIPER_SHARD_INDEX=str(part+1),XIPER_SHARD_TOTAL='16')
                subprocess.run(['python3','/tmp/exclude_worker.py'],env=e,stdout=out,check=True)
        print('static done',shard,flush=True)
    f=Path('/tmp/qgrid');f.mkdir(exist_ok=True)
    with (dest/'events.jsonl').open('wb')as out:
        for tag,i,j,data in v['shards'][shard]:
            src=Path(os.environ['XIPER_RUN_IN'],str(j),'bundle.sh').read_bytes()
            assert sha(src)==v['engines'][j]
            a=point(tag,v['profiles'],data)
            b=compact([i,a])
            env=dict(os.environ,XIPER_POINT=base64.b64encode(zlib.compress(b,9)).decode(),XIPER_RUN_OUT=str(f))
            print('batch',tag,i,len(a),flush=True)
            subprocess.run(['sh','-e'],input=src,env=env,check=True)
            for key in ('env','outcomes'):
                p=f/(key+'.jsonl')
                lines=p.read_bytes().splitlines()
                assert len(lines)==(1 if key=='env'else len(a))
                for line in lines:
                    out.write(compact([shard,tag,i,key,json.loads(line)])+b'\n')
                p.unlink()
            out.flush()
if __name__=='__main__':
    assert int(os.environ['XIPER_SHARD_TOTAL'])==8
    execute(json.loads(Path('/tmp/work.json').read_bytes()),int(os.environ['XIPER_SHARD_INDEX'])-1)
