"""Pinned public snapshot comparison. Stored distances are inputs, not new certificates."""
from pathlib import Path
from collections import Counter
from hashlib import sha1
import tarfile,json,sys,subprocess,csv
ROOT=Path('results/runs')
COMMIT='1bb55bfb58f953770019f626afde8ff22e33054a'
ARCHIVE=ROOT/'census/challenge.tar.gz'
def summarize(d,path,blob):
    checks=d['checks'];n=d['n'];k=d['k']
    if d['code_type']=='CSS':rows=checks['X']+checks['Z']
    else:rows=[list(set(row['X'])|set(row['Z'])) for row in checks['S']]
    degree=Counter(i for row in rows for i in row)
    w=max(map(len,rows));deg=max(degree.values())
    loc=d.get('locality') or {}
    coord=loc.get('coordinates');span=capacity=integer=None
    if coord and len(coord)==n and w<=8 and (k>=6 or w<=5):
        integer=all(isinstance(v,(int,float)) and float(v).is_integer() for t in coord for v in t[:2])
        capacity=max(Counter(tuple(t[:2]) for t in coord).values())
        span=max(max(pts)-min(pts) for row in rows if row for pts in zip(*(coord[q][:2] for q in row)))
    dist=d['distance']['d']
    return dict(path=path,git_blob=blob,kind=d['code_type'],n=n,k=k,d=dist,max_check=w,max_degree=deg,
                family=d.get('family'),layers=loc.get('layers'),integer_coords=integer,max_span=span,capacity=capacity,
                Q=k*dist*dist/n)
def scan():
    tree=json.loads((ROOT/'challenge-tree.json').read_text())
    assert tree['sha']==COMMIT and not tree['truncated']
    blobs={e['path']:e['sha'] for e in tree['tree'] if e['path'].startswith('codes/') and e['path'].endswith('.json')}
    if not ARCHIVE.exists():
        ARCHIVE.parent.mkdir(exist_ok=True)
        subprocess.run(['curl','--fail','--location','--silent','--show-error','--retry','2',
                        'https://codeload.github.com/unitaryfoundation/qldpc-challenge/tar.gz/'+COMMIT,'-o',str(ARCHIVE)],check=True)
    items=[]
    with tarfile.open(ARCHIVE,'r|gz') as tar:
        for member in tar:
            if not member.isfile():continue
            path=member.name.partition('/')[2]
            if path not in blobs:continue
            body=tar.extractfile(member).read()
            blob=sha1(b'blob '+str(len(body)).encode()+b'\0'+body).hexdigest()
            assert blobs.pop(path)==blob
            items.append(summarize(json.loads(body),path,blob))
    assert not blobs
    with open('results/public_census.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
    print('hashed',len(items),Counter(v['kind'] for v in items))
    band=[v for v in items if v['max_check']<=5 and v['d']>=12]
    best=max(band,key=lambda v:v['Q'])
    print('weight <=5, reported d >=12',len(band),'best score',best['path'],best['Q'])
    assert len(band)==88 and best['path']=='codes/288-4-20.json'
    for n,k,d,w in [(320,8,16,5),(360,8,18,5),(360,6,20,5),(278,18,13,8),(333,18,14,8),(388,18,16,8),(446,18,18,8),(485,18,19,8)]:
        hits=[v for v in items if v['max_check']<=w and v['n']<=n and v['k']>=k and v['d']>=d]
        if w==5:assert not hits
        fits=[v for v in hits if v['max_span'] is not None and v['integer_coords'] and v['max_span']<=3 and v['capacity']<=2 and v['max_degree']<=w]
        print(n,k,d,'dominators',len(hits),'CSS',sum(v['kind']=='CSS' for v in hits),'known layout matches',len(fits),'missing coordinates',sum(v['max_span'] is None for v in hits),[v['path'] for v in (hits if w==5 else fits)[:5]])
    for w in [5,8]:
        sub=[v for v in items if v['max_check']<=w and v['kind']=='CSS' and v['d']>6 and v['n']<=485]
        if w==8:sub=[v for v in sub if v['max_span'] is not None and v['integer_coords'] and v['max_span']<=3 and v['capacity']<=2 and v['max_degree']<=8]
        print(w,len(sub),[(v['path'],v['Q']) for v in sorted(sub,key=lambda v:-v['Q'])[:8]])
if __name__=='__main__':scan()
