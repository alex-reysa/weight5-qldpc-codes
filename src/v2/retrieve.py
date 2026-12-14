"""Recover UTF-8 Xiper outputs on hosts lacking /proc/self/fd, checking manifest hashes."""
import sys,subprocess,json,hashlib,time,base64,gzip,os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from cloud import ROOT,project
def call(*a):
    for i in range(4):
        p=subprocess.run(['xiper','run',*map(str,a),'--json'],capture_output=True,text=True)
        if p.returncode==0:return json.loads(p.stdout)
        if i==3:raise RuntimeError(p.stderr)
        time.sleep(1<<i)
def download(tag,runid,only=None):
    project()
    d=ROOT/tag
    d.mkdir(parents=True,exist_ok=True)
    manifest=call('outputs',runid,'out')
    (d/'manifest.json').write_text(json.dumps(manifest,indent=1)+'\n')
    def save(f):
        p=Path(f['path'])
        if only and p.name not in only:return
        assert str(p).startswith('out/') and not '..' in p.parts
        dst=d/p;dst.parent.mkdir(exist_ok=True,parents=True)
        h=f['sha256'].split(':')[-1]
        if dst.exists() and hashlib.sha256(dst.read_bytes()).hexdigest()==h:return
        chunks=[]
        if f['bytes']:
            def page(i,k=400):
                # A cloud read is capped at 400 lines / 64 KiB. Persist
                # each verified range independently so a temporary
                # disconnect cannot lose a nearly complete large artifact.
                cache=Path('results/runs/xiper-pages')/str(manifest['number'])/h
                part=cache/f'{i}-{k}.part'
                if part.exists():o=json.loads(part.read_bytes())
                else:
                    o=call('read',runid,'--out',p,'--from-line',i,'--lines',k)['output']
                    if f['bytes']>65000:
                        cache.mkdir(parents=True,exist_ok=True)
                        temp=part.with_suffix('.'+str(os.getpid())+'.tmp')
                        temp.write_text(json.dumps(o))
                        temp.replace(part)
                assert o['fromLine']==i and o['toLine']>=i,(i,str(o)[:140])
                assert o['toLine']-i+1==len(o['lines'])
                return o
            r=page(1);chunks.extend(r['lines'])
            if p.suffix=='.b64' and r['toLine']<r['totalLines']:
                # Cloud read has a 64 KiB page cap. b64 has uniform lines.
                step=max(1,r['toLine']-1)
                def batch(i):
                    a=page(i,step)
                    assert a['toLine']==min(i+step-1,r['totalLines'])
                    return a['lines']
                with ThreadPoolExecutor(4) as workers:
                    for ls in workers.map(batch,range(r['toLine']+1,r['totalLines']+1,step)):chunks.extend(ls)
            else:
                while r['toLine']<r['totalLines']:
                    r=page(r['toLine']+1);chunks.extend(r['lines'])
        data='\n'.join(chunks).encode()
        for body in (data,data+b'\n'):
            if len(body)==f['bytes'] and hashlib.sha256(body).hexdigest()==h:break
        else:raise ValueError((p,len(data),f['bytes']))
        dst.write_bytes(body)
        if dst.suffix=='.b64':dst.with_suffix('').write_bytes(gzip.decompress(base64.b64decode(body)))
        for item in (Path('results/runs/xiper-pages')/str(manifest['number'])/h).glob('*.part'):item.unlink(missing_ok=True)
        print(dst,len(body),'OK',flush=True)
    with ThreadPoolExecutor(6) as pool:list(pool.map(save,manifest['files']))
    print(manifest['runId'],manifest['state'],manifest['result'])
if __name__=='__main__':download(sys.argv[1],sys.argv[2],sys.argv[3:] or None)
