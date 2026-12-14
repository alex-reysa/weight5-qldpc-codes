"""Lift every short witness used in a finite matching obstruction into a real memory."""
from hook_cover import *
from circuit_archive import assemble,audit_faults
from concurrent.futures import ProcessPoolExecutor
N='qc_396_6_22'
def case(t):
    name,key,i=t
    doc=load_doc(name);x,z,s=bare_lr(doc,(2,2))
    p=SCAN/name
    item=read(p/f'cover_{key}.json')
    M=item['choices'][i]
    choose_cubic_matching(x,z,s,key,M)
    b,C,S=('X',x,z)if key=='Z'else('Z',z,x)
    ce,se,h=bare.extension(s,C,S,key)
    q,links=item['witnesses'][i];index={tuple(v.nonzero()[0]):j+doc['n']for j,v in enumerate(h)}
    w=q+[index[tuple(pair)]for pair in links]
    support(ce,se,w);assert len(w)==item['upper'][i]
    result=[]
    for r in [1,doc['d']]:
        c,I=assemble(x,z,s,b,r,.001,'standard','bare')
        dem=c.detector_error_model()
        # An explicit upper bound needs only the column look-up, with no
        # distance solver and no lower bound on the unselected extensions.
        cols=np.vstack((ce,I['logical']@np.column_stack([np.eye(doc['n'],dtype=np.uint8),h.T])%2))
        requested=[[ (bits(T[j]for j in ce[:,k].nonzero()[0]),bits(cols[len(ce):,k].nonzero()[0]))for k in w]for T in I['blocks']]
        needed={v for row in requested for v in row}
        table={}
        from circuits import bits as bytebits,events
        for j,(ds,ls,pr) in enumerate(events(dem)):
            sig=bytebits(ds),bytebits(ls)
            if sig in needed:table[sig]=j
        for row in requested:
            if all(t in table for t in row):break
        chosen=[table[k]for k in row];mask=audit_faults(dem,chosen)
        result.append(dict(rounds=r,indices=chosen,observable=mask))
    return dict(i=i,bound=len(w),tests=result)
from circuits import bits
def replay(save=False,key='Z',workers=3,name=N):
    caps=transfer(name,key,verify=True)
    assert len(caps)==56 and max(caps)==20
    f=SCAN/name/f'physical_cover_{key}.json'
    with ProcessPoolExecutor(workers)as po:
        rows=[]
        for r in po.map(case,[(name,key,i) for i in range(len(caps))]):
            rows.append(r)
            if len(rows)%10==0:print(key,len(rows),flush=True)
    if save:put(f,rows)
    else:assert read(f)==rows
    print('PASS 56 projected perfect matchings',key,flush=True)
if __name__=='__main__':replay('save'in sys.argv,'X' if 'X' in sys.argv else 'Z')
