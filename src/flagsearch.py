from itertools import combinations_with_replacement,combinations
from functools import lru_cache

def toggles(k,path=()):
    if len(path)==2*k:yield path;return
    for a in range(min(k,max(path,default=-1)+2)):
        if path.count(a)<2:yield from toggles(k,path+(a,))

def valid(n,k,p,q):
    col={(1<<i,0) for i in range(k)}
    tag=0;i=0
    for j in range(n+1):
        a=(1<<j)-1
        col.add((tag,a))
        while i<2*k and p[i]==j:
            tag^=1<<q[i];col.add((tag,a));i+=1
    def wt(b):return min(b.bit_count(),n-b.bit_count())
    return all(wt(b)<=1 for a,b in col if not a) and all(wt(b^d)<=2 for (a,b),(c,d) in combinations(col,2) if a==c) and all(wt(b^d^f)<=3 for (a,b),(c,d),(e,f) in combinations(col,3) if a^c==e)

@lru_cache(None)
def find(n):
    if n<=3:return (),()
    for k in range(1,6):
        for p in combinations_with_replacement(range(1,n),2*k):
            if p[0]!=1 or p[-1]!=n-1:continue
            for q in toggles(k):
                if valid(n,k,p,q):return p,q
    raise ValueError(n)

if __name__=='__main__':
    for n in range(4,9):print(n,find(n),flush=True)
