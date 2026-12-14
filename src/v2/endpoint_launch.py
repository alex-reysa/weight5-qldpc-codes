"""Filter a fixed high-score neighbourhood for nonuniform endpoint changes."""
from codes import *
import cloud,watch
import zlib,base64
from collections import Counter
DIR=OUT/'search/endpoints'
tag='endpoints'
def parts():
    rows=[]
    for i,row in enumerate(map(json.loads,open(OUT/'search/ceiling.jsonl'))):
        if row['s']==10 and row['L'] in (20,21):
            rows.append([i,row['L'],row['shifts']])
    return [rows[i::16]for i in range(16)]
def launch(save):
    bags=parts();d=DIR/'points'
    batch=[base64.b64encode(zlib.compress(json.dumps([i,bag],separators=(',',':')).encode(),9))for i,bag in enumerate(bags)]
    print(len(bags),sum(map(len,bags)),max(map(len,batch)))
    assert max(map(len,batch))<3900
    d.write_bytes(b'\n'.join(batch)+b'\n')
    x=(ROOT/'src/v2/venv.sh').read_text()
    x=x[:x.index('/tmp/v/bin/python -m pip install -q --only-binary')]+"/tmp/v/bin/python -m pip install -q --only-binary=:all: numpy==2.5.5 python-sat==1.9.dev27\n"
    (DIR/'v.sh').write_text(x)
    inputs=[Path('src/v2/endpoint_cuts.py'),Path('src/v2/endpoint_worker.py'),DIR/'v.sh']
    cmd='. /tmp/v.sh; /tmp/v/bin/python /tmp/endpoint_worker.py'
    print('payload',len(cloud.payload(inputs,cmd)))
    if save:
        cloud.start(tag,inputs,cmd,d,16,30,reduce=cloud.zipped(['trials.jsonl']),memory=3)
        watch.fetch(tag)
def verify(save=False):
    from endpoint_cuts import direct
    import resume_points
    p,_=resume_points.collect(tag,['trials.jsonl'],save)
    data=parts()
    assert [json.loads(zlib.decompress(base64.b64decode(v)))for v in (DIR/'points').read_bytes().splitlines()]==[[i,w]for i,w in enumerate(data)]
    want={(j,s,L,g):[(x*s)%L for x in V]for bag in data for j,L,V in bag for s in [1,-1] for g in ([20]if L==20 else[21,20])}
    passed=[];counts=Counter()
    for i,v,L,g,a,c,dt,m in map(json.loads,open(p/'trials.jsonl')):
        q=want.pop((i,v,L,g))
        assert c>=0 and dt>=0 and a in (True,False,None)
        counts[L,g,str(a)]+=1
        if not a:assert m is None;continue
        assert len(m)==10*L and max(m)<=30*L and min(m)>=1
        passed.append([i,v,L,g,m])
    assert not want
    print('endpoint preliminary SAT',sorted(counts.items()))
    f=DIR/'initial.json'
    if save:put(f,sorted(passed))
    assert sorted(passed)==read(f)
    return sorted(passed)
if __name__=='__main__':
    if 'launch' in sys.argv or 'check' in sys.argv:launch('launch'in sys.argv)
    else:verify('save'in sys.argv)
