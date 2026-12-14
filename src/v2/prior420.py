"""Audit the actual 420-qubit BB at the upper end of the pinned snapshot."""
from codes import *
from zipfile import ZipFile
def make_420():
    name='420-4-22'
    with ZipFile(ROOT/'benchmarks/challenge-codes.zip') as a:body=a.read('codes/'+name+'.json')
    spec=dict(family='census',id=name,hash=hashlib.sha256(body).hexdigest())
    perms=[[210*u+14*((i+di)%15)+(j+dj)%14 for u in range(2)for i in range(15)for j in range(14)]
           for di,dj in [(1,0),(0,1)]]
    data=certify(spec,'prior420',perms=perms,independent=False)
    assert data['independent_roots']==2 and data['k']==4
    put(OUT/'controls/prior420.json',data);print(data['distances'],flush=True)
    return data
if __name__=='__main__':make_420()
