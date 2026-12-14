"""Verify and unpack a coarse scope. Run IDs belong to shards. Individual
point strings have an audit view, never invented reducer or point manifests.
"""
from coarse import *
from functools import lru_cache
from collections import defaultdict
from stats import checkfiles
from ledger import shape
def groups():
    return [f.parent.name for f in sorted(C.glob('*/assignment.json'))if (D/f.parent.name/'scope.txt').exists()]
def group_for(tag):
    ans=[s for s in groups() if tag in read(C/s/'assignment.json')['tasks']]
    if not ans:return
    assert len(ans)==1
    return ans[0]
def audit_plan(name):
    d=D/name;rec=read(C/name/'assignment.json');tasks=rec['tasks']
    files,cmd,ids,reducer=command(name,tasks,rec['ex'])
    cfg=read(C/name/'work.json')
    src=read(d/'job.json');x=src['cmd']
    shape(d,src,x)
    assert cfg['check']==verify(cfg)
    assert src['command']==cmd and src['files']=={f:digest(ROOT/f)for f in files}
    assert zlib.decompress((d/'source.z').read_bytes())==cloud.payload([ROOT/f for f in files],cmd).encode()
    input_args=[]
    for tag in ids:
        checkfiles(tag)
        a=D/tag
        assert digest(a/'bundle.sh')==digest(a/'out/bundle.sh')
        input_args+=['--in',read(a/'manifest.json')['runId']]
    assert x[7:]==['--threads','4','--memory','6','--minutes',str(minutes(name)),*input_args,
                   '--shards','8','--width','8','--reduce',reducer+' # v2-'+name]
    for tag,indices in tasks.items():
        assert len(set(indices))==len(indices)
        if tag in full:assert indices==list(range(len(lines(tag))))
        ref=engine(tag)
        assert read(M/tag/'source.json')==dict(bundle=ref,id=read(D/ref/'manifest.json')['runId'])
    assert (tasks,rec['ex'])==standard(name)
    print('verified batched inputs',name,len(ids),sum(map(len,tasks.values())),cfg['check'][:16],flush=True)
    return cfg
def folder(name,tag):return C/name/tag
def coverage():
    """Cross-check the planned last batch against every original point string.

    Use only successful entries in the original scopes and their replacements.
    This check works before dispatch. After collection the full audit also
    verifies the actual JSONL returned from every shard.
    """
    import point_view
    expected=Counter()
    observed=Counter()
    seeds=set()
    batches=Counter()
    for f in sorted(M.glob('*/jobs.json')):
        tag=f.parent.name
        jobs=read(f)
        entries=lines(tag)
        assert sorted(u for i in range(len(entries)) for u in get(tag,i))==sorted(jobs)
        for row in jobs:
            assert row[-1] not in seeds
            seeds.add(row[-1])
        for q in entries:expected[tag,q]+=1
        for path in [D/tag,*sorted(D.glob(tag+'_retry*'))]:
            if not path.exists():continue
            if point_view.direct(path.name):
                data=point_view.view(path.name)[0]
            elif (path/'out/index.json').exists():
                checkfiles(path.name)
                data=read(path/'out/index.json')
            else:continue
            for item in data['entries']:
                if item.get('result')=='passed':
                    assert item['state']=='completed'
                    observed[tag,item['point']]+=1
    for group in ['close1','close2']:
        tasks,ex=standard(group)
        cfg,ids=config(tasks,ex)
        assert cfg==read(C/group/'work.json')
        for items in cfg['shards']:
            for tag,i,j,tape in items:
                raw=compact([i,point(tag,cfg['profiles'],tape)])
                q=base64.b64encode(zlib.compress(raw,9)).decode()
                assert q==lines(tag)[i] and ids[j]==engine(tag)
                observed[tag,q]+=1
                batches[group]+=1
    assert len(seeds)==6522 and max(expected.values())==1
    def tags(v):return Counter(tag for tag,q in v.elements())
    assert expected==observed,('gaps',tags(expected-observed),'overlaps',tags(observed-expected))
    print('PASS input coverage',len(seeds),'seeds',len(expected),'points',dict(batches),flush=True)
@lru_cache(4)
def audit(name,save=False):
    cfg=audit_plan(name)
    d=D/name;checkfiles(name)
    view=read(d/'out/index.json')
    assert view['scope']==(d/'scope.txt').read_text().strip()
    assert len(view['entries'])==8
    sources=[]
    lost={}
    if name=='close2':
        import batch_restore
        lost,retry,sub,second=batch_restore.audit()
        sources.append((retry,sub,second,{}))
    sources.insert(0,(cfg,d,view,lost))
    expect={}
    packs=defaultdict(lambda:defaultdict(list))
    for config,folder_d,trace,omit in sources:
        for k,part in enumerate(config['shards']):
            row=trace['entries'][k]
            assert row['index']==k+1 and row['point']==str(k+1)
            if k in omit:
                assert row['runId']==omit[k]['runId'] and row['outputs']=='none'
                continue
            assert row['state']=='completed'and row['result']=='passed'and row['outputs']=='mounted'
            for tag,i,j,data in part:
                assert (tag,i) not in expect
                expect[tag,i]=(k,point(tag,config['profiles'],data),row,trace['scope'])
        with (folder_d/'out/events.jsonl').open()as raw:
            for line in raw:
                k,tag,i,kind,obj=json.loads(line)
                assert kind in ['env','outcomes'] and expect[tag,i][0]==k
                assert expect[tag,i][3]==trace['scope']
                packs[tag,i][kind].append(obj)
    tags=read(C/name/'assignment.json')['tasks']
    assert set(packs)==set(expect)=={(t,i)for t,indices in tags.items()for i in indices}
    result={}
    keys=['code','schedule','basis','model','p','rounds','shots','seed']
    for tag,indices in tags.items():
        path=folder(name,tag)
        if save:path.mkdir(exist_ok=True)
        combined={k:bytearray()for k in ['env','outcomes']}
        info=[]
        for i in indices:
            sh,jobs,run,origin=expect[tag,i]
            block=packs[tag,i]
            env,=block['env']
            assert env['point']==i
            assert sorted([[r[k]for k in keys]for r in block['outcomes']])==sorted(jobs)==sorted(get(tag,i))
            for k,data in combined.items():
                for r in block[k]:data+=compact(r)+b'\n'
            info.append(dict(point=lines(tag)[i],scope=origin,shard=sh+1,shard_id=run['runId'],
                             state=run['state'],result=run['result'],index=i,shots=sum(row[-2]for row in jobs)))
        for k,data in combined.items():
            f=path/(k+'.jsonl')
            if save:f.write_bytes(data)
            assert f.read_bytes()==data
        trace=dict(tag=tag,scope=view['scope'],batch=name,entries=info)
        if save:put(path/'trace.json',trace)
        assert read(path/'trace.json')==trace
        result[tag]=(path,trace)
        print('checked batch',name,tag,len(indices),sum(q['shots']for q in info),flush=True)
    return result
def take(group,tag):return audit(group)[tag]
if __name__=='__main__':
    name=sys.argv[1]
    if name=='coverage':coverage()
    elif 'plan'in sys.argv:audit_plan(name)
    else:audit(name,'save'in sys.argv)
