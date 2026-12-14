"""Unequal periodic orbits, with commuting cubic-sparse horizontal blocks.
An incidence of a block joins all pairs differing by its shift modulo
the gcd. The product identity still holds. The two parity matrices may
now differ: number per input vertex, and number per output vertex.
"""
from itertools import combinations,product
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from math import prod,gcd,lcm,ceil,isqrt
from codes import read,put,graph,solve,gf2_rank,OUT
from bases import kernel
import json,sys,time
import numpy as np
import networkx as nx
DIR=OUT/'search/mixed'
@lru_cache(None)
def patterns(d):
    return [r for r in product(range(1,5-d),repeat=d)if sum(r)<=3]
def supports(n):
    bank=defaultdict(list)
    def accept(G):
        d=tuple(sorted(dict(G.degree).values()))
        key=d,tuple(sorted((min(G.degree[v],G.degree[w]),max(G.degree[v],G.degree[w]))for v,w in G.edges()))
        if any(nx.is_isomorphic(H,G)for H in bank[key]):return False
        bank[key].append(G)
        return True
    todo=[]
    for T in nx.nonisomorphic_trees(n):
        if max(dict(T.degree).values())<=3 and accept(T):todo.append(T)
    for T in todo:
        parts=nx.bipartite.color(T)
        v,u=sorted(([i for i,t in parts.items()if t==k]for k in [0,1]),key=len)
        if T.size()*2==3*n:continue
        yield nx.relabel_nodes(T,{a:i for i,a in enumerate(v+u)},copy=True),len(v)
        for i,j in product(v,u):
            if T.has_edge(i,j) or T.degree(i)==3 or T.degree(j)==3:continue
            H=T.copy();H.add_edge(i,j)
            if accept(H):todo.append(H)
def ratio_rows(T,a):
    n=len(T);vs=[sorted(T[i])for i in range(n)]
    edges=sorted((i,j)for i in range(a)for j in vs[i])
    tree=list(nx.bfs_edges(T,0))
    arcs=[(i,j)for i,j in edges if (i,j)not in tree and(j,i)not in tree]
    # Fix the local vertex counts, then use consistency of their ratios.
    # For minimal positive lengths the scale is uniquely fixed.
    for seq in product(*(patterns(len(r))for r in vs)):
        d={}
        for i,c in enumerate(seq):
            for x,j in enumerate(vs[i]):d[i,j]=c[x]
        num=[1]*n;den=[1]*n
        for i,j in tree:
            m,q=num[i]*d[i,j],den[i]*d[j,i];s=gcd(m,q)
            num[j]=m//s;den[j]=q//s
        if any(num[i]*den[j]*d[i,j]!=num[j]*den[i]*d[j,i]for i,j in arcs):continue
        z=lcm(*den)
        size=[m*z//q for m,q in zip(num,den)]
        if min(size)==max(size)or sum(size)>420:continue
        mat=[[i,j-a,gcd(d[i,j],d[j,i])]for i,j in edges]
        yield size[:a],size[a:],mat

def arrays(M,N,mat):
    E=np.zeros((len(M),len(N)),np.uint8);F=E.copy()
    for i,j,w in mat:
        g=gcd(M[i],N[j]);E[i,j]=w*M[i]//g;F[i,j]=w*N[j]//g
    assert E.sum(0).max()<=3 and F.sum(1).max()<=3
    return E,F
def bounds(E,M,N):
    # Each projected codeword lifts with at most half of each active row.
    # On a maximal forest of distinct two-endpoint rows, choose the input
    # sites successively to match the endpoints, paying nothing on the tree.
    for v in kernel(E%2):
        sites=[j for j in range(len(N))if v>>j&1]
        yield 0,2*min(N[j]for j in sites)
        g=E[:,sites]
        active=[i for i,r in enumerate(g)if r.any()]
        q=sum(M[i]for i in active);w=len(sites)
        label=list(range(w))
        for i in sorted(active,key=M.__getitem__,reverse=True):
            if g[i].sum()!=2 or g[i].max()!=1:continue
            s,t=[label[j]for j in np.flatnonzero(g[i])]
            if s==t:continue
            q-=M[i];label=[s if x==t else x for x in label]
        yield w,q

def keep(M,N,mat):
    E,F=arrays(M,N,mat)
    u,v=kernel(E%2),kernel(F.T%2)
    k=(len(u)+1).bit_length()+(len(v)+1).bit_length()-2
    if not k:return
    n=sum(M+N)
    top=420//n
    goal=lambda scale:max(12,isqrt((18 if n*scale<=300 else 22)*n*scale//(3*k))+1)
    # For a run of t*g input edges the image of any incidence of
    # primitive modulus g is t mod 2 on that whole target. At intermediate
    # lengths include the uncovered fraction as a residual term.
    cost=list(bounds(E,M,N))+list(bounds(F.T,N,M))
    for rev,words in [(False,v),(True,u)]:
        if not words:continue
        R,T=(N,M)if rev else(M,N)
        for j,length in enumerate(T):
            terms=[(b if rev else a,w) for a,b,w in mat if (a if rev else b)==j]
            widths=[gcd(R[i],length)for i,w in terms]
            if min(widths)==length:continue
            for r in range(1,length):
                cover=0;pay=0
                for (i,w),g in zip(terms,widths):
                    t=(2*r+g)//(2*g)
                    if (t*w)%2:cover^=1<<i
                    pay+=abs(r-t*g)*w*(R[i]//g)
                if any((q&cover).bit_count()%2 for q in words):
                    cost.append((2,2*pay))
                    if pay==0:return
    low=max([ceil(100/n),ceil(2/min(M+N))]+[ceil(w/gcd(M[i],N[j]))for i,j,w in mat])
    valid=[]
    for s in range(low,top+1):
        g=goal(s)
        if all(w+c*s//2>=g for w,c in cost):valid.append([s,g])
    if valid:return dict(M=M,N=N,mat=mat,k=k,scales=valid)
def sig(G):
    m,n,e=G['M'],G['N'],G['mat']
    g=nx.Graph()
    for i,t in enumerate(m+n):g.add_node(i,L=t)
    for i,j,b in e:g.add_edge(i,len(m)+j,w=b)
    return g
def prune(rows):
    seen=defaultdict(list)
    for row in rows:
        G=sig(row)
        key=tuple(sorted((v['L'],tuple(sorted((G.nodes[j]['L'],G[i][j]['w'])for j in G[i])))for i,v in G.nodes(data=True)))
        if any(nx.is_isomorphic(G,H,node_match=lambda x,y:x==y,edge_match=lambda x,y:x==y)for H in seen[key]):continue
        seen[key].append(G);yield row

def check(p,save=False):
    t=time.monotonic();cnt=Counter();kept=[]
    for G,a in supports(p):
        cnt['supports']+=1
        for row in ratio_rows(G,a):
            cnt['relations']+=1
            case=keep(*row)
            if case:
                kept.append(case);cnt['screen']+=1
    rows=list(prune(kept));cnt['projections']=len(rows)
    cnt['instances']=sum(len(r['scales'])for r in rows)
    print(p,cnt,Counter(r['k']for r in rows),round(time.monotonic()-t,2),flush=True)
    f=DIR/f'size{p}.json'
    if save:
        DIR.mkdir(exist_ok=True)
        put(f,dict(counts=cnt,projections=rows))
    else:assert read(f)['projections']==rows
    return rows
if __name__=='__main__':
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1):check(n,'save'in sys.argv)
