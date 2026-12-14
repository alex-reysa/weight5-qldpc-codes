"""Baseline matrices from the pinned archive and V1 with fresh two-sector distances."""
from codes import *
from concurrent.futures import ThreadPoolExecutor
import time
from zipfile import ZipFile
NAMES=['clp_320_8_16','clp_320_8_16_small','clp_360_8_18','clp_360_6_20','ibm_144_12_12']
REFS=['180-4-15','192-4-16','240-4-18','288-4-20','300-8-14']
def build_control(name):
    start=time.monotonic()
    if name in NAMES:
        d=read(ROOT/'results'/(name+'.json'))
        spec=d['spec'];perms=d['symmetry_generators'];target=d['d']
    else:
        with ZipFile(ROOT/'benchmarks/challenge-codes.zip') as a:body=a.read('codes/'+name+'.json')
        spec={'family':'census','id':name,'hash':hashlib.sha256(body).hexdigest()}
        d=json.loads(body);n=d['n'];target=int(name.split('-')[-1])
        name='prior'+str(n);perms=[]
    doc=certify(spec,name,perms=perms,independent=False)
    assert doc['distances']=={'X':target,'Z':target} and doc['k']==d['k']
    print(name,doc['distances'],round(time.monotonic()-start,3),flush=True)
    put(OUT/'controls'/(name+'.json'),doc)
if __name__=='__main__':
    with ThreadPoolExecutor(5) as pool:list(pool.map(build_control,REFS+NAMES))
