"""Take a deterministic, balanced-distance representative from each open point."""
from frontier import *
def choose_front():
    records=prev()
    for t in frontier(set(records)|known()):
        if t in known():continue
        n,k,d=t;item=records[t];v=item['record']['input']
        name=(('mask' if v.get('spec',{}).get('family')=='masked' else 'qc')+'_%d_%d_%d')%t;path=OUT/'codes'/(name+'.json')
        if path.exists():continue
        spec=quartet(v) if 's' in v else v['spec']
        doc=certify(spec,name,independent=max(item['record']['ds'])<=18)
        assert doc['d']==d and doc['k']==k and doc['n']==n
        doc['provenance']=dict(search=item['file'],selected=v);put(path,doc)
        print(name,doc['distances'],doc['Q'],[r.get('nodes') for r in doc['certification'].values()],flush=True)
if __name__=='__main__':choose_front()
