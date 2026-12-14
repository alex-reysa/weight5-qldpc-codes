"""Verify compressed extraction and recycled flag schedules using the same static and hook proofs."""
from circuit_archive import *
PEAK='qc_396_6_22'
N8='qc_400_8_19'
BASE=HEAD+[N8]
P5=[n for n in PRIOR if not n.startswith('ibm_')]+['prior420']
COMPRESSED=BASE+P5+[PEAK,"qc_378_6_21","mask_252_6_16"]
def series(names=None,save=False,workers=4,skip=False):
    jobs=[]
    for n in (names or COMPRESSED):
        for k in PERIOD:
            if n==PEAK and skip and k=='bare7':continue
            for b in 'XZ':jobs.append((n,k,b,save,False))
    with ProcessPoolExecutor(workers) as pool:items=list(pool.map(run_1,jobs))
    for row in items:
        st=row['memory'];d=row['d'];kind=row['kind'];T=PERIOD[kind]
        assert st[1]['ticks']-st[0]['ticks']==(d-1)*T
        if kind=='bare7':
            ref=read(CIR/row['name']/('bare_'+row['basis']+'.json'))
            assert row['d_circ']==ref['d_circ']
        else:assert row['d_circ']==d
    return items
if __name__=='__main__':series([s for s in sys.argv[1:] if s!='skip'],True,3,'skip' in sys.argv)
