"""Recover successful point evidence when a reducer did not return outputs.

Use only original Xiper runs and source labels. Rows are identified by the
worker's original point index, the uncompressed batch and its exact seeds.
An offline concatenation is always labeled as such. It has no fake run ID.
"""
from retrieve import *
from codes import put,read,digest,OUT
from resume_points import pointfile,metadata
import zlib
def capture(tag,i,single=False):
    project()
    folder=ROOT/tag
    u=call('read',i,'--lines',1)
    cmd=read(folder/'job.json')['cmd']
    expected=zlib.decompress((folder/'source.z').read_bytes()).decode() if single else cmd[cmd.index('--reduce')+1]
    assert u['checks'][0]['label']==expected
    assert u['number']==i and u['state']=='canceled' and not u['log']['lines']
    data={k:u.get(k)for k in ('number','state','result','runId','how','said','checks')}
    if single:
        q=folder/'scope.txt'
        if not q.exists():q.write_text(u['runId']+'\n')
        assert q.read_text().strip()==u['runId']
        put(folder/'failure.json',data)
    else:put(folder/'reducer-loss.json',data)
    print('verified failed command',tag,i,u['runId'],flush=True)
def direct(tag):
    return any((ROOT/tag/name).is_file() for name in ('reducer-loss.json','dispatch-stop.txt'))
def view(tag):
    """Construct a local view. Index is zero-based in recorded worker JSON,
    one-based for Xiper sweep inputs. Do not write a substitute cloud index."""
    d=ROOT/tag
    order=validate(tag)
    c=read(d/'job.json')['cmd']
    if (d/'dispatch-stop.txt').exists():
        # No reducer ID exists when the scope ends at point preparation.
        assert not (d/'reducer-loss.json').exists() and not (d/'out/index.json').exists()
        import re
        prefix=(d/'dispatch-stop.txt').read_text().strip()
        msg=re.fullmatch(r'xiper: Point (\d+): (.+)',prefix)
        r=order[int(msg[1])-1]
        assert r['state']=='canceled' and msg[2] in r['said']
        loss=None
    else:
        loss=read(d/'reducer-loss.json')
        assert loss['checks'][0]['label']==c[c.index('--reduce')+1]
        assert loss['state']=='canceled' and loss['result'] is None
    pts=pointfile(c).read_text().splitlines()
    series=[]
    for i,pt in enumerate(pts,1):
        m=order[i-1]
        series.append(dict(m,point=pt,index=i,outputs='mounted'if m['result']=='passed' else 'none'))
    return dict(scope=(d/'scope.txt').read_text().strip(),kind='point audit',entries=series),loss
def records(tag,numbers):
    project()
    d=ROOT/tag;dest=d/'points-audit'
    command=zlib.decompress((d/'source.z').read_bytes()).decode()
    def inspect(i):
        f=dest/f'label-{i}.json'
        if f.exists():return read(f)
        o=call('read',i,'--lines',1)
        if o['checks'][0]['label']!=command:
            return None
        assert o['number']==i
        if o['state'] in ('queued','running'):
            print('pending',i,flush=True);return
        rec={k:o.get(k)for k in ('runId','number','state','result','how','said','checks','subject')}
        if rec['state']=='completed'and rec['result']=='passed':
            t=f'{tag}/points-audit/{i}'
            download(t,i)
            root=ROOT/t
            assert read(root/'manifest.json')['runId']==rec['runId']
            label=read(root/'out/env.jsonl')['point']
            rec['point']=label
        put(f,rec)
        print(tag,i,rec['state'],rec['result'],rec.get('point'),flush=True)
        return rec
    with ThreadPoolExecutor(3)as pool:
        a=[v for v in pool.map(inspect,numbers)if v]
    print('matching commands',len(a),[v['number']for v in a])
def validate(tag,save=False):
    from stats import checkfiles
    d=ROOT/tag;dest=d/'points-audit'
    command=zlib.decompress((d/'source.z').read_bytes()).decode()
    pts=pointfile(read(d/'job.json')['cmd']).read_text().splitlines()
    slots={}
    for j,pt in enumerate(pts):
        i,data=json.loads(zlib.decompress(base64.b64decode(pt)))
        assert i not in slots
        slots[i]=j,pt,data
    broken={q['runId']:q['index']for r in metadata(tag)for q in r['lost']}
    order={};files=['env.jsonl','outcomes.jsonl']
    for label in sorted(dest.glob('label-*.json')):
        v=read(label);i=v['number']
        assert v['checks'][0]['label']==command and label.stem=='label-'+str(i)
        if v['runId']in broken:
            j=broken[v['runId']]
        else:
            assert v['result']=='passed' and v['state']=='completed'
            checkfiles(f'{tag}/points-audit/{i}')
            md=read(dest/str(i)/'manifest.json')
            assert md['number']==i and md['runId']==v['runId']
            folder=dest/str(i)/'out'
            q=read(folder/'env.jsonl')['point']
            assert q==v['point']
            j,pt,data=slots[q]
            obs=[json.loads(s)for s in (folder/'outcomes.jsonl').read_text().splitlines()]
            keys=['code','schedule','basis','model','p','rounds','shots','seed']
            assert sorted([[r[k]for k in keys]for r in obs])==sorted(data)
        assert j not in order
        order[j]=v
    assert set(order)==set(range(len(pts)))
    live=[str(order[j]['number'])for j in range(len(pts))if order[j]['runId']not in broken]
    for name in files:
        data=b''.join((dest/i/'out'/name).read_bytes()for i in live)
        if save:(dest/name).write_bytes(data)
        assert (dest/name).read_bytes()==data
        if (d/'out/index.json').exists():
            assert sorted((d/'out'/name).read_bytes().splitlines())==sorted(data.splitlines())
    if (d/'out/index.json').exists():
        idx=read(d/'out/index.json')
        assert [v['runId']for v in idx['entries']]==[order[i]['runId']for i in range(len(pts))]
    print('verified original point files',tag,len(live),len(pts),flush=True)
    return order
if __name__=='__main__':
    tag=sys.argv[1]
    if len(sys.argv)>3:records(tag,range(int(sys.argv[2]),int(sys.argv[3])+1))
    validate(tag,'save'in sys.argv)
