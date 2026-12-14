"""End-to-end paired sensitivity experiment with OSD-0/CS-2/CS-3/CS-4."""
from series import *
from supplement import EXTRA
from pathlib import Path
CSREF='csbench'
SOURCE='cs_engine'
def source():
    # A separate binary. Preserve the exact BP and OSD-0 implementation.
    s=(ROOT/'src/v2/packed_bp.c').read_text()
    def sub(old,new):
        nonlocal s
        assert s.count(old)==1
        s=s.replace(old,new)
    sub('int lanes(void)', '#include "cs_kernel.h"\nint lanes(void)')
    sub('int decode(', 'int decode_cs(')
    sub('int ne=ptr[n];','size_t stride=(size_t)n*shots;double *price=alloc(8*n);for(int i=0;i<n;i++)price[i]=log(1./prior[i]);\n int ne=ptr[n];')
    sub('if(!iters[s])prefix[s]=osd(&q,rows,ptr,d,llr,b,res);','''if(!iters[s]){
            prefix[s]=osd(&q,rows,ptr,d,llr,b,res);
            if(prefix[s])comb(&q,rows,ptr,d,llr,b,res,price,stride);
        }
        if(iters[s]||!prefix[s])for(int j=1;j<=3;j++)memcpy(res+stride*j,res,n);''')
    sub('clear(q);','clear(q);free(price);')
    return s
def setup():
    d=MC/SOURCE;d.mkdir(exist_ok=True)
    ex=d/'examples.json';ex.write_text(json.dumps(examples(HEAD+PRIOR+EXTRA[:1]),separators=(',',':')))
    c=d/'cs.c';c.write_text(source())
    files=[Path('src/v2')/v for v in ('cs_kernel.h','cs_worker.py','mc_worker.py','decoder_fast.py','schedules.py','venv.sh')]+[ex,c]
    cmd='gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/cs.c -o /tmp/cs.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/cs_worker.py'
    return stage.stage(SOURCE,files,cmd)
def design(tag):
    if tag==CSREF:
        rows=[]
        for n in [3,5,7]:
            for b in 'XZ':
                v=['rot'+str(n),'rot',b,'standard',.005,n];rows.append([*v,64,seed(tag,*v)])
        for code,mode in [('qc_300_8_15','bare'),('qc_400_8_19','flag'),('ibm_144_12_12','bare'),('rot18','rot')]:
            v=[code,mode,'Z','si1000',.005,18 if mode=='rot' else load_doc(code)['d']];rows.append([*v,128,seed(tag,*v)])
        return rows
    assert tag=='cs_hi'
    variants=[(n,s) for n in HEAD+EXTRA[:1]+['prior288','ibm_144_12_12'] for s in ['bare','flag']]+[('rot15','rot'),('rot18','rot')]
    return list(jobs(tag,variants,lambda n,s,d,b,m,p:4096 if p in [.003,.005] else 0))
if __name__=='__main__':
    if sys.argv[1]=='setup':setup()
    if sys.argv[-1] in [CSREF,'cs_hi']:
        tag=sys.argv[-1];launch(tag,SOURCE,design(tag),minutes=120,parts=4 if tag==CSREF else 16,mem=8)
