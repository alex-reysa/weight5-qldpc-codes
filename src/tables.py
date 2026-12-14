"""Produce machine-readable tables from the actual search logs and shot counts."""
import json,csv,math
from pathlib import Path
from artifacts import OUT,NAMES
from tiles import build,shorten,coords
from itertools import chain
import numpy as np

def rows(path):
    return [json.loads(s) for s in path.read_text().splitlines() if s.strip()]

def table(path,records):
    with open(path,'w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader()
        writer.writerows(records)

def screen():
    runs=OUT/'runs';pending={}
    for f in ['groups','mirrors']:
        allcases=[c for item in rows(runs/(f+'.jsonl')) for c in item['wins'].values()]
        pending[f]=[c for c in allcases if not (c.get('group')=='C15xD12' and c['n']==360 and c['k']==6 and c['upper']==20)]
    for f in ['cyclic','highk']:
        pending[f]=[r['best'] for r in rows(runs/(f+'.jsonl')) if r['best']]
    for f in ['w6-33','w6-34','w6-44']:
        pending[f]=json.loads((runs/(f+'.json')).read_text())
    pending['early_grafts']=rows(runs/'grafts.jsonl')
    pending['other_sizes']=[json.loads(s) for s in open(runs/'sizes.log') if s.startswith('{')]
    pending['single_solver_only']=[dict(path=f'runs/clean{i}.json',spec=f'runs/clean{i}.spec') for i in (18,19)]
    pending['other_lifts']=[v for key in ['voltage','max'] for v in rows(runs/(key+'.jsonl'))
                            if 'lift'+str(v['r'])+'_'+str(v['i']) not in NAMES]
    pending['small_groups']=[v for v in rows(runs/'small_actions.jsonl') if v['shifts']!=[1,2,2]]
    obj={'status'  :'SCREENING_ONLY','description':'Selected search traces. Upper means a screening ceiling, sometimes loose. target is a proposed cut threshold only. Later exact results supersede earlier estimates. Use no entries as records.', 'candidates':pending}
    (OUT/'uncertified_candidates.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')

def summarize():
    keys=['compact_benchmarks','lift_benchmarks','benchmarks','extra_benchmarks','shortest_benchmarks','parent_benchmarks','repeated_memory','repeated_flagged','short_schedule']
    entries=[]
    for key in keys:
        for r in rows(OUT/(key+'.jsonl')):
            e={k:r[k] for k in ('code','basis','rounds','model','p','shots','failures','osd','seed','p_block')}
            e['lower95'],e['upper95']=r['wilson95']
            e['source']=key
            entries.append(e)
    entries.sort(key=lambda e:(e['source'],e['code'],e['model'],e['basis'],e['p']))
    table(OUT/'noise_sweeps.csv',entries)
    print(len(entries),sum(r['shots'] for r in entries))
    lookup={(r['code'],r['basis'],r['model'],r['p']):r for r in entries if r['rounds']==1 and r['source']!='short_schedule'}
    comp=[]
    for f in ['lift400','lift8_13','lift9_128','groups5_0','clean12','clean13','clean14','clean15','clean16','clean17','clean20']:
        code=json.load(open(OUT/(NAMES[f]+'.json')));n,k,d=(code[key] for key in ('n','k','d'))
        for key,r in lookup.items():
            if key[0]!=f:continue
            ref=lookup[('rot'+str(d),)+key[1:]]
            def block(rate):return 1-(1-rate)**k
            comp.append(dict(code=code['name'],basis=r['basis'],model=r['model'],p=r['p'],k=k,d_circ=d,
                             failures=r['failures'],shots=r['shots'],P=r['p_block'],lo=r['lower95'],hi=r['upper95'],
                             patch_failures=ref['failures'],patch_shots=ref['shots'],P_surface_block=block(ref['p_block']),
                             surface_lo=block(ref['lower95']),surface_hi=block(ref['upper95']),
                             physical=code['circuit']['qubits'],surface_physical=k*(2*d*d-1)))
    table(OUT/'matched_surface.csv',comp)
    cuts=[]
    for f,name in NAMES.items():
        if not f.startswith('clean'):continue
        doc=json.load(open(OUT/(name+'.json')));s=doc['spec'];x,z,pos=build({**s,'cuts':[]})
        labels=list(range(len(pos)));degrees=[]
        for a,q in s['cuts']:
            j=labels.index(q);degree=int((x if a=='X' else z)[:,j].sum())
            degrees.append(degree)
            x,z=shorten(x,z,pos,j,a,4,4,8);pos=np.delete(pos,j,axis=0);labels.pop(j)
        cuts.append(dict(code=name,parent=2*s['lx']*s['ly'],n=len(pos),r1=degrees.count(1),r2=degrees.count(2),
                         Q=doc['Q'],qubits=doc['circuit']['qubits'],cx=doc['circuit']['cx_layers_per_period']))
    table(OUT/'grafting.csv',cuts)
if __name__=='__main__':screen();summarize()
