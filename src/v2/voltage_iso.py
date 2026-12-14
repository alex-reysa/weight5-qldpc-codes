"""Compare simple cycle presentations under lift-preserving graph symmetries."""
from codes import *
import networkx as nx,itertools
def lifts(A,B,sgns=(1,-1),interchange=True):
    assert A['a']==B['a'] and A['a']==A['b']==B['b']and A['L']==B['L']
    s=A['a'];L=A['L']
    def graph(S):return nx.Graph((i,s+j,dict(t=t))for i,j,t in S['edges'])
    ga,gb=map(graph,(A,B))
    for phi in nx.isomorphism.GraphMatcher(ga,gb).isomorphisms_iter():
        flip=phi[0]>=s
        if flip and not interchange:continue
        for sign in sgns:
            shift={0:0}
            for i,j in nx.bfs_edges(ga,0):
                delta=gb[phi[i]][phi[j]]['t']*(1-2*flip)-sign*ga[i][j]['t']
                shift[j]=(shift[i]+delta*(1 if j<s else -1))%L
            if all((shift[i]-shift[j]+sign*ga[i][j]['t']-(1-2*flip)*gb[phi[i]][phi[j]]['t'])%L==0 for i in range(s)for j in ga[i]):
                yield phi,flip,sign,shift
def strong():
    F=OUT/'search/ceiling-exact.jsonl'
    for r in map(json.loads,open(F)):
        if r['n']==400 and min(r['ds'])==19:yield r['index'],quartet(r['input'])
if __name__=='__main__':
    a,b=strong()
    print(a[0],b[0],[(t,s)for p,t,s,w in lifts(a[1],b[1])])
    for f in ('qc_396_6_22','qc_378_6_21','qc_400_8_19'):
        S=read(OUT/'codes'/(f+'.json'))['spec']
        print(f,[(t,s)for p,t,s,w in lifts(S,S)])
