from codes import *
def select(filename,n,target):
    rows=[json.loads(l) for l in open(OUT/'search'/(filename+'.jsonl'))]
    keep=[r['input'] for r in rows if r['n']==n and len(r['ds'])==2 and min(r['ds'])==target]
    def tie(v):
        # prefer a small image of the edge voltages, then lexicographic order
        return len(set(v['shifts'])),v['shifts']
    v=min(keep,key=tie);spec=quartet(v)
    name=f"qc_{n}_{8 if v['s']==10 else 6}_{target}"
    doc=certify(spec,name)
    doc['provenance']=dict(search=filename,selected=v)
    put(OUT/'codes'/(name+'.json'),doc)
    print(name,len(keep),doc['distances'],doc['Q'],[q['nodes'] for q in doc['certification'].values()],v,flush=True)
if __name__=='__main__':
    for n,d in ((168,12),(280,14),(300,15)):select('q1-exact',n,d)
    for n,d in ((240,12),(260,13)):select("q2-exact",n,d)
