"""End-to-end offline circuit archive replay and size/sector summary."""
from circuit_archive import *
import surface_archive, pipeline_archive, cover_proof, extra_hook
from matching import matchings
from stats import csvout
from collections import Counter
NAMES=HEAD+PRIOR+['qc_400_8_19','prior420','qc_396_6_22']+extra_hook.ADD+['qc_342_6_19','qc_378_6_21','mask_252_6_16']
def matrix_summary(save=False):
    lines=[]
    for n in NAMES:
        for j in ('bare','flag','shared',*PERIOD):
            if j=='shared' and n in PRIOR+['prior420']:continue
            if j in PERIOD and n not in pipeline_archive.COMPRESSED:continue
            a,b=[read(CIR/n/f'{j}_{k}.json')for k in 'XZ']
            assert a['d_circ']==b['d_circ'] and a['qubits']==b['qubits']
            if ordinary(j)!='bare':assert a['d_circ']==a['d']
            for u,v in zip(a['memory'],b['memory'],strict=True):
                assert u['ticks']==v['ticks'] and u['qubits']==v['qubits']
                lines.append(dict(code=n,n=a['n'],k=a['k'],d=a['d'],rounds=u['rounds'],schedule=j,
                    qubits=u['qubits'],ticks=u['ticks'],cx_layers=u['cx_layers'],d_Xmem=a['d_circ'],d_Zmem=b['d_circ'],
                    e_X=u['errors'],e_Z=v['errors'],n_X=u['detectors'],n_Z=v['detectors']))
    from stats import clock_path
    clocks=[(code,'selective10',16,10)for code in ['qc_378_6_21','qc_396_6_22']]
    clocks+=[('mask_252_6_16','free7',11,7),('mask_252_6_16','cycle11',16,11)]
    for code,kind,start,period in clocks:
        doc=load_doc(code);d=doc['d']
        cert=read(clock_path(code,kind)/'archive.json')
        for t in (1,d):
            u,v=[next(y for y in cert if y['rounds']==t and y['model']=='standard' and y['basis']==b)for b in 'XZ']
            assert u['ticks']==v['ticks']==start+(t-1)*period and u['qubits']==v['qubits']==2*doc['n']
            assert u['projection']['d_circ']==v['projection']['d_circ']==d
            lines.append(dict(code=code,n=doc['n'],k=doc['k'],d=d,rounds=t,schedule=kind,
                qubits=u['qubits'],ticks=u['ticks'],cx_layers=u['cx_layers'],d_Xmem=d,d_Zmem=d,
                e_X=u['errors'],e_Z=v['errors'],n_X=u['detectors'],n_Z=v['detectors']))
    for code,kind,start,period in [('qc_396_6_22','bare21',12,7),('qc_396_6_22','seven21',10,7),
            ('qc_396_6_22','full22',11,7),('qc_396_6_22','phase22',11,7),('qc_396_6_22','five21',12,9),('qc_378_6_21','full21',11,7),
            ('qc_378_6_21','minimum21',11,7)]:
        doc=load_doc(code);d=doc['d']
        cert=read(CIR/'selective'/code/'refine'/kind/'archive.json')
        for t in (1,d):
            u,v=[next(y for y in cert if y['rounds']==t and y['model']=='standard' and y['basis']==b)for b in 'XZ']
            assert u['ticks']==v['ticks']==start+(t-1)*period and u['qubits']==v['qubits']==2*doc['n']
            distance=22 if kind in ('full22','phase22')else 21
            assert u['bare']['distance']==v['bare']['distance']==distance
            lines.append(dict(code=code,n=doc['n'],k=doc['k'],d=d,rounds=t,schedule=kind,
                qubits=u['qubits'],ticks=u['ticks'],cx_layers=u['cx_layers'],d_Xmem=distance,d_Zmem=distance,
                e_X=u['errors'],e_Z=v['errors'],n_X=u['detectors'],n_Z=v['detectors']))
    for d in surface_archive.DIST:
        cert=read(CIR/f'rot{d}/proof.json')
        for t in [1,d]:
            u,v=[next(y for y in cert[b] if y['rounds']==t and y['noise']=='standard')for b in 'XZ']
            assert u['ticks']==v['ticks'] and u['qubits']==v['qubits']==2*d*d-1
            lines.append(dict(code='rot'+str(d),n=d*d,k=1,d=d,rounds=t,schedule='rot',
                qubits=u['qubits'],ticks=u['ticks'],cx_layers=4*t,d_Xmem=u['d_circ'],d_Zmem=v['d_circ'],
                e_X=u['errors'],e_Z=v['errors'],n_X=u['detectors'],n_Z=v['detectors']))
    lines.sort(key=lambda r:(r['code'],r['schedule'],r['rounds']))
    assert len({(v['code'],v['schedule'],v['rounds'])for v in lines})==len(lines)
    csvout(CIR/'schedule_summary.csv',lines,save)
    print('circuit table',len(lines),'basis pairs',len(lines)*4,'circuit/DEM pairs',flush=True)
    return lines
def match_table():
    # All 60 retained solves per sector for the 400-qubit matching scan.
    name='qc_400_8_19';doc=load_doc(name)
    for key in 'XZ':
        counter=Counter()
        for i,M in enumerate(matchings(doc,key)):
            q=read(SCAN/name/'match'/f'{key}_{i}.json')
            assert q['choice']==M and q['i']==i and q['key']==key
            x,z,s=bare_lr(doc)
            choose_cubic_matching(x,z,s,key,M)
            c,b,h=bare.extension(s,z if key=='X'else x,x if key=='X'else z,key)
            proof=q['proof']
            assert proof['witness_verified'] and proof['coverage_scope']=='full' and proof['witness_source']!='supplied'
            assert proof['exact_distance']==proof['distance_lower_bound']==proof['distance_upper_bound']==q['d']
            witness(c,b,proof['witness'],q['d'])
            counter[q['d']]+=1
        assert counter=={17:47,19:13},counter
def early_certificates():
    for basis,sector in [('X','Z'),('Z','X')]:
        for t in (1,15):
            q=read(CIR/f'early_cert_{sector}{t}.json')
            assert set(q)=={'distance','extended_n','hook_witness','fault_witness','events'}
            for sched in ('bare','bare7'):
                report=read(CIR/'qc_300_8_15'/f'{sched}_{basis}.json')
                row,=[r for r in report['memory'] if r['rounds']==t]
                assert all(row['projection'][key]==val for key,val in q.items())
    print('PASS early 300-site witnesses against both unflagged clocks',flush=True)

def initial400(resolve=True):
    """Check the superseded exploratory order independently of the release grid."""
    name='qc_400_8_19'
    with ProcessPoolExecutor(3) as pool:
        items=list(pool.map(run_1,[(*t,False,resolve,True)for t in tasks([name])]))
    assert len(items)==6
    for q in items:assert q['d_circ']==(17 if q['kind']=='bare'else 19)
    print('PASS initial exploratory 400-site archive (24 circuit/DEM pairs)',flush=True)

def verify(workers=4,resolve=True,cover=True):
    matrix_summary();match_table()
    early_certificates()
    initial400(resolve)
    import marks_hook
    marks_hook.analyze()
    print('Rebuilding conventional schedules, with one fresh extension solve per sector.',flush=True)
    # Start the most expensive Rust solves first.
    names=['qc_396_6_22','prior420','qc_378_6_21']+[n for n in NAMES if n not in ('qc_396_6_22','prior420','qc_378_6_21')]
    run(names,save=False,resolve=resolve,workers=workers)
    # Same hook sets and equivalent signature columns, independently checked
    # against every generated event on the compressed timelines.
    pipeline_archive.series(save=False,workers=workers)
    with ProcessPoolExecutor(workers) as pool:
        fs=[pool.submit(surface_archive.one_surface,t,False) for t in surface_archive.DIST]
        for f in fs:f.result()
    if cover:
        for name in ['qc_396_6_22','qc_378_6_21']:
            for key in 'XZ':cover_proof.replay(False,key,workers,name)
    import hybrid_check,hybrid_min,general_proof
    hybrid_min.allchecks()
    general_proof.allchecks()
    for code in (hybrid_check.PEAK,hybrid_check.NEXT):hybrid_check.validate(code,resolve=resolve)
    import pulse_verify,pulse_min,short_matching,all_match
    short_matching.verify()
    all_match.verify()
    short_matching.mask()
    import strong_verify
    short_matching.tight378()
    import hook_defects
    hook_defects.verify()
    with ProcessPoolExecutor(6) as pool:
        jobs=[pool.submit(strong_verify.archive,strong_verify.PEAK,label,False,resolve)for label in ('full22','phase22','bare21','seven21')]
        jobs.extend(pool.submit(strong_verify.archive,strong_verify.NEXT,t,False,resolve)for t in ('full21','minimum21'))
        for job in jobs:job.result()
    strong_verify.archive(strong_verify.PEAK,'seven21',False,False,True)
    pulse_min.verify()
    for label in ('cycle11','free7'):pulse_verify.archive(label,resolve=resolve)
    print('PASS all V2 circuits',flush=True)
if __name__=='__main__':
    if 'initial400'in sys.argv:initial400()
    elif 'save'in sys.argv:matrix_summary(True);match_table()
    else:verify(workers=4,resolve='cached'not in sys.argv,cover='skip'not in sys.argv)
