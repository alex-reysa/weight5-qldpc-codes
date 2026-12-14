"""Additional circuit-distance checks along the dimension-eight curve."""
from hook_scan import *
from matching import matchings,run_match
ADD=['qc_240_8_12','qc_260_8_13','qc_280_8_14','qc_340_8_17']
def try_sector(item):
    name,k=item;doc=load_doc(name)
    for j in range(3):run((name,'lr',j,[j if k=='X' else 2,j if k=='Z' else 0],k))
    lr=[read(SCAN/name/f'lr_{j}_{k}.json')['d'] for j in range(3)]
    sets=matchings(doc,k)
    print(name,k,lr,len(sets),flush=True)
    if min(max(lr),doc['d'])<doc['d']:
        for i,v in enumerate(sets):
            r=run_match((name,k,i,v))
            if r['d']==doc['d']:
                print('attained',name,k,i,flush=True)
                break
        else:print('incomplete distance',name,k,flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(try_sector,itertools.product(ADD,'XZ')))
