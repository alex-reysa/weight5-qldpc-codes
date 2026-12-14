"""Repeat signed-incidence tests at k=6,8 length thresholds."""
import curve_opt
from dihedral_six import *
def extra():
    for name in ('g7_0','g10_1','a6_3','a9_28'):
        m,*_=di.profile(name);s=len(m);u=int(math.log2(len(di.kernel(m))+1))
        for L,g in curve_opt.ranges()[s,s-u,name=='a6_3']:
            if any(l==L and a<=g for l,a in di.strict(name)):continue
            for v,num in di.signreps(name):
                forms=di.linear(name,v)
                if name=='a6_3' and any(len(k[0])==1 and not any(k[-1])for k,R in forms):continue
                if any(int(di.bound(k,L).max())<g for k,R in forms):continue
                h,visits=solve(name,v,L,g)
                if h:
                    print('extra',name,v,L,g,len(h))
                    h=prune(name,v,L,g,h)
                yield [name,list(v),L,g,h]
if __name__=='__main__':
    y=list(extra());print(len(y),sum(len(w[-1])for w in y),flush=True)
    with open(OUT/'search/dihedral-extra.json','w')as fp:json.dump(y,fp)

def verify():
    from fano_piece import piece
    y=list(extra())
    assert len(y)==54 and all(not row[-1]and row[0]=='g7_0' for row in y)
    assert json.loads((OUT/'search/dihedral-extra.json').read_text())==y
    E,V,P,H,last,aut=piece()
    assert abs(round(np.linalg.det(P)))==1 and di.gf2_rank((H.reshape(-1,7)%2).astype(np.uint8))==7
    a,q,t,h,masks,C=next(di.cards('g7_0'))
    assert len(masks)==7 and len(t)==len(h)==3
    assert sorted(e[:2]for e in t+h)==list(itertools.combinations(range(4),2))
    for L in (13,14,15):
        for b in itertools.product([0,1],repeat=3):
            if any(b):assert int(di.bound(di.desc(t,h,masks,b),L).max())<L
    print('PASS dihedral cubic fixed-k curves for k>=6',flush=True)
