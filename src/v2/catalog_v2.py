"""Recompute the entire pinned comparison and the Pareto table offline."""
from release import *
from upstream import COMMIT
from census import summarize
import io,math
ARCHIVE=ROOT/'benchmarks/challenge-codes.zip'
def pinned():
    assert digest(ARCHIVE)=='014e2fc1bb7a758d25ee7c41d2627155d9998343a5ce44a1b9b4864742426d02'
    csvfile=ROOT/'results/public_census.csv'
    with csvfile.open() as fp:table=list(csv.DictReader(fp))
    source={};reported=Counter()
    with ZipFile(ARCHIVE) as f:
        names=[t for t in f.namelist() if t.startswith('codes/') and t.endswith('.json')]
        assert len(names)==len(set(names))==len(table)==4996
        for name in names:
            data=f.read(name)
            obj=json.loads(data)
            sha=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
            r=summarize(obj,name,sha);source[name]=r
            if r['max_check']<=5 and r['d']>=12:
                conf=[v.get('confidence','unspecified') for v in obj['distance'].values() if isinstance(v,dict)]
                reported[','.join(sorted(set(conf))) or 'unspecified']+=1
    for r in table:
        raw=source[r['path']]
        assert {k:'' if v is None else str(v) for k,v in raw.items()}==r,r
    active=list(source.values());r5=[r for r in active if r['max_check']<=5 and r['d']>=12]
    assert len(r5)==88 and max(r5,key=lambda r:r['Q'])['path']=='codes/288-4-20.json'
    assert sorted(census())==sorted((r['n'],r['k'],r['d'])for r in active if r['max_check']<=5)
    return active,dict(commit=COMMIT,total=len(source),css=sum(v['kind']=='CSS' for v in active),weight5=sum(v['max_check']<=5 for v in active),
                       high_distance=len(r5),confidence=dict(reported),bounded=sum(100<=r['n']<=420 for r in r5))
def regression(file,rows,save=False):
    s=io.StringIO();w=csv.DictWriter(s,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    if save:file.write_text(s.getvalue())
    else:assert file.read_text()==s.getvalue(),file

def minimum_lengths(codes,docs,old,combined,save):
    """Recover both Pareto sets from the inverse problem at fixed k and d.

    A finite minimum is a frontier point iff strengthening either
    requirement by one strictly increases that minimum.
    """
    prior=[(v['n'],v['k'],v['d']) for v in codes if v['max_check']<=5 and v['n']<=420 and v['d']>=12]
    found={codekey(v): v['name'] for v in docs}
    both=prior+list(found)
    assert all(100<=n<=420 and 1<=k<=12 and 12<=d<=26 for n,k,d in both)
    keys=[(k,d) for k in range(1,13) for d in range(12,27)]
    def envelope(pool,expected):
        a={(k,d):min((n for n,j,h in pool if j>=k and h>=d),default=math.inf)
           for k,d in keys}
        strict={(n,k,d) for (k,d),n in a.items()
                if n<min(a.get((k+1,d),math.inf),a.get((k,d+1),math.inf))}
        assert sorted(strict)==expected
        return a
    previous=envelope(prior,old)
    current=envelope(both,combined)
    out=[]
    for k,d in keys:
        a,b=previous[k,d],current[k,d]
        assert a>=b
        best=[p for p in combined if p[0]==b and p[1]>=k and p[2]>=d]
        assert bool(best)==math.isfinite(b)
        label='absent' if math.isinf(b) else 'extended' if math.isinf(a) else 'shorter' if b<a else 'equal'
        out.append(dict(min_k=k,min_d=d,max_n=420,archive_n=a if math.isfinite(a) else '',
                        combined_n=b if best else '',change=label,
                        data_saved=a-b if math.isfinite(a) else '',
                        triples=' '.join('-'.join(map(str,p)) for p in best),
                        sources=' '.join(found.get(p,'archive') for p in best)))
    regression(OUT/'minimum_length.csv',out,save)
    print('Minimum lengths',len(out),'requirements',dict(Counter(v['change'] for v in out)),flush=True)
def shelf(save=False,require_all=True):
    codes,archive=pinned();docs=products();new=set(map(codekey,docs))
    if require_all:
        retained={k for k in prev() if 100<=k[0]<=420 and k[2]>=12}
        expected=set(frontier(known()|retained))-set(census())
        assert new==expected,(new-expected,expected-new)
    prior=set(census());front=set(frontier(prior))
    rows=[];analytic={};names=set()
    for d in docs:
        n,k,a=codekey(d)
        assert (n,k,a) not in prior and d['name'] not in names;names.add(d['name'])
        atn=max((q for p,b,q in prior if p<=n and b>=k),default=0)
        smaller=min((p for p,b,q in prior if q>=a and b>=k),default=None)
        assert atn<a and (not smaller or smaller>n)
        lifted=compressed(d)
        cert=d['certification']
        rows.append(dict(name=d['name'],n=n,k=k,d=a,d_X=d['distances']['X'],d_Z=d['distances']['Z'],Q=format(k*a*a/n,'.8f'),
             s=lifted.get('s',''),L=lifted['L'],rank_X=d['rank'][0],rank_Z=d['rank'][1],
             X_nodes=cert['X']['nodes'],Z_nodes=cert['Z']['nodes'],prior_d_at_n=atn,prior_n_at_d=smaller,
             origin=d.get('provenance',{}).get('search','session1')))
        assert all(t['excluded_through']==d['distances'][b]-1 for b,t in cert.items())
    def focus(t):return t[2]>=12 and 100<=t[0]<=420
    old=sorted(t for t in front if focus(t));combined=sorted(t for t in frontier(new|prior) if focus(t))
    removed=[v for v in old if v not in combined]
    minimum_lengths(codes,docs,old,combined,save)
    best=max(docs,key=lambda d:d['Q']);small=max((r for r in docs if r['n']<=300),key=lambda r:r['Q'])
    def peak(r):return dict(n=r['n'],k=r['k'],d=r['d'],Q=r['Q'],relative_to_288=r['Q']/(4*20**2/288)-1)
    report=dict(snapshot=archive,prior=old,combined=combined,removed=removed,contributed=len(new),v1=sum(d['name'] in V1 for d in docs),through_300=peak(small),through_420=peak(best))
    f=OUT/'catalog.json'
    if save:put(f,report)
    else:assert read(f)==json.loads(json.dumps(report))
    regression(OUT/'frontier.csv',rows,save)
    tiles=[]
    for p in sorted((OUT/'companion').glob('tile_*.json')):
        d=read(p);a=d['audit'];w=sorted(map(int,d['weights']))
        tiles.append(dict(parent=a['source'],n=d['n'],k=d['k'],d_X=d['distances']['X'],d_Z=d['distances']['Z'],
            Q=format(d['Q'],'.8f'),removed_X=' '.join(map(str,a['trivial']['X'])),removed_Z=' '.join(map(str,a['trivial']['Z'])),
            min_weight=min(w),max_weight=max(w),max_degree=max(map(int,d['degrees'])),box='x'.join(map(str,a['max_box'])),
            layers=a['layers'],max_occupancy=a['max_occupancy']))
    regression(OUT/'companion/locality.csv',tiles,save)
    distribution(save)
    print('archive',archive,'old',len(old),'removed',len(removed),'new',len(new),'combined',len(combined),flush=True)
    return report
if __name__=='__main__':shelf('save' in sys.argv,'draft' not in sys.argv)
