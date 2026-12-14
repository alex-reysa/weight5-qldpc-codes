"""Use QEDist in cutoff mode for screening extensions. Only exact replay
with an explicit matching upper witness is used in final schedules."""
from hybrid_select import *
import json,subprocess,time
def find(name,key,opt,limit=12):
    d,C,S,L,m,sets,Ms=case(name,key)
    ce,se,h,labels=extension(name,key,opt)
    x,z=(se,ce)if key=='X' else (ce,se)
    w=d['d']-1
    inp=dict(schema='cssdist.code.v1',name='input',n=x.shape[1],hx=sparse(x),hz=sparse(z))
    now=time.monotonic()
    with tempfile.TemporaryDirectory()as tmp:
        (Path(tmp)/'matrix.json').write_text(json.dumps(inp))
        cmd=[str(QEDIST),'certify','matrix.json','--sector',key.lower(),'--cutoff',str(w),'--threads','1','--protocol','w30-auto','--timeout',str(limit),'--json']
        q=subprocess.run(cmd,capture_output=True,cwd=tmp,text=True)
    if q.returncode not in [0,10,75]:raise RuntimeError((q.returncode,q.stderr[:200]))
    o=json.loads(q.stdout)
    a=o.get('witness')
    print(name,key,opt,q.returncode,None if a is None else len(a),o.get('distance_lower_bound'),round(time.monotonic()-now,2),flush=True)
    if a is not None and len(a)<=w:
        support(ce,se,a)
        rec=dict(name=name,key=key,choice=opt,proof=o,d=len(a),support=[t for t in a if t<2*m],
               hooks=[h[t-2*m]for t in a if t>=2*m],
               needed=sorted({labels[t-2*m] for t in a if t>=2*m}))
        path=DIR/name/key/('cut'+''.join('f'if t==-2 else str(t)for t in opt)+'.json')
        put(path,rec)
        return True
    return False
if __name__=='__main__':
    name,key=PEAK,'Z'
    opt=recommend(name,key)[1]
    find(name,key,opt)
