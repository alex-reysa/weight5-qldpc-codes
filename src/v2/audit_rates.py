"""Independent statistical check using binomial tails and the score equation.

All inputs are the public CSV columns. There is no inverse beta function,
plotting code or trial regeneration here. CSV values have 13 significant digits.
"""
import csv
import math
from pathlib import Path
import sys
import numpy as np
from scipy.stats import binom

MC=Path(__file__).resolve().parents[2]/'results/v2/mc'


def data(name):
    with (MC/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def key(r):
    return r['code'],r['schedule'],r['basis'],r['model'],float(r['p']),int(r['rounds'])


def check_tails(h,n,lo,hi,alpha):
    h,n=np.asarray(h),np.asarray(n)
    a,b=np.asarray(lo),np.asarray(hi)
    assert np.all((0<=a)&(a<=h/n)&(h/n<=b)&(b<=1))
    assert np.all(a[h==0]==0) and np.all(b[h==n]==1)
    # P_l(X >= h) and P_u(X <= h) are the two inverted tests.
    residual=np.r_[binom.sf(h-1,n,a)[h>0],binom.cdf(h,n,b)[h<n]]-alpha/2
    assert np.max(np.abs(residual))<1e-7,np.max(np.abs(residual))
    return np.max(np.abs(residual))


def block(p,rounds,copies):
    v=float(p)
    assert 0<=v<=1
    return 1-(1-v)**(int(rounds)/int(copies))


def check_row(s,r,copies,matched):
    # Invert each per-round entry to a single-block estimate.
    cols=['p_L','low','high']
    cols+=['wilson_low','wilson_high'] if matched else ['wilson_L_low','wilson_L_high']
    for field,raw in zip(cols,('P_block','CP_low','CP_high','Wilson_low','Wilson_high'),strict=True):
        p=block(r[field],s['rounds'],copies)
        v=float(s[raw])
        # At c>d the inverse near one has unbounded derivative. Test the
        # forward survival probability as well, bracketing the printed value
        # before applying the inverse to avoid an artificial loss of precision.
        w=float(r[field])
        if copies>int(s['rounds']):
            expected=1-(1-v)**(copies/int(s['rounds']))
            assert abs(w-expected)<2e-12,(field,w,expected)
            assert block(max(0,w-1.e-13),s['rounds'],copies)-2e-11<=v
            assert v<=block(min(1,w+1.e-13),s['rounds'],copies)+2e-11
        else:assert abs(p-v)<2e-11,(field,p,v)


def raw(rows):
    h,n,a,b=([float(r[k]) for r in rows] for k in ['failures','shots','CP_low','CP_high'])
    diff=check_tails(h,n,a,b,.05)
    for r in rows:
        h,n=int(r['failures']),int(r['shots'])
        assert 0<=h<=n and n>0 and abs(float(r['P_block'])-h/n)<1e-13
        x,y=map(float,(r['Wilson_low'],r['Wilson_high']))
        assert 0<=x<=h/n<=y<=1
        assert (h!=0 or x==0) and (h!=n or y==1)
        for p in (x,y):
            assert abs(abs(p-h/n)-1.959963984540054*math.sqrt(p*(1-p)/n))<5e-11
        check_row(r,r,1,False)
    print('PASS binomial tails, Wilson score and round rates',len(rows),'rows, maximum tail residual',diff,flush=True)


def boundaries():
    """Apply the independent checks to exact-zero, interior and saturated data."""
    from stats import rates
    for n in (1024,65536,524288):
        for h in (0,1,n//2,n-1,n):
            for d in (12,16,22):
                s=dict(rounds=d,**rates(h,n,d))
                for c in (1,2,3,8,12,24):
                    q=rates(h,n,d,c)
                    if h==0:assert q['wilson_L_low']==q['low']==q['p_L']==0
                    if h==n:assert q['wilson_L_high']==q['high']==q['p_L']==1
                    check_row(s,q,c,False)
    print('PASS rate endpoint and replication tests',270,flush=True)


def bisect_exact(counts,alpha=.025):
    """Independently invert two-sided tail probabilities by bisection."""
    h,n=np.array(counts).T
    def invert(upper):
        a=np.zeros_like(n,dtype=float)
        b=np.ones_like(a)
        for _ in range(56):
            mid=(a+b)/2
            right=binom.cdf(h,n,mid)>alpha/2 if upper else binom.sf(h-1,n,mid)<alpha/2
            a=np.where(right,mid,a)
            b=np.where(right,b,mid)
        return np.where(h==n,1.,b) if upper else np.where(h==0,0.,a)
    lo,hi=invert(False),invert(True)
    check_tails(h,n,lo,hi,alpha)
    return dict(zip(counts,zip(lo,hi)))


def verify_slopes(rows,slopes):
    curves={}
    for r in rows:
        name,clock,b,m,p,d=key(r)
        q=curves.setdefault((name,clock,b,m,d),{})
        assert p not in q
        q[p]=r
    counts=sorted(set((int(r['block_failures']),int(r['block_shots']))for r in rows))
    lim=bisect_exact(counts)
    want={(k,a,b,t) for k in curves for a,b in ((.0008,.005),(.0015,.003),(.002,.004))
          for t in ('block','matched')}
    for s in slopes:
        d=int(s['rounds'])
        k=(s['code'],s['schedule'],s['basis'],s['model'],d)
        p,q=float(s['p_low']),float(s['p_high'])
        want.remove((k,p,q,s['normalization']))
        c=int(s['copies'])
        f,g=curves[k][p],curves[k][q]
        assert c==(1 if s['normalization']=='block' else int(f['copies']))
        assert int(s['logical_bits'])==c*int(f['k'])
        assert int(s['d_circ'])==int(f['d_circ'])
        def end(row,which):
            h,n=int(row['block_failures']),int(row['block_shots'])
            assert (h,n)==(int(s['fail_'+which]),int(s['total_'+which]))
            def rate(x):
                return -math.expm1(math.log1p(-x)/d*c) if x<1 else 1.
            assert abs(float(s['risk_'+which])-rate(h/n))<1e-12
            lo,hi=lim[h,n]
            return h,n,rate(h/n),rate(lo),rate(hi)
        h,n,x,xlo,xhi=end(f,'low')
        j,t,y,ylo,yhi=end(g,'high')
        status='zero' if h*j==0 else 'saturated' if h==n or j==t else 'interior'
        assert s['status']==status and bool(s['slope'])==(status=='interior')
        def check(name,u,v):
            if not u:assert s[name]=='+inf'
            elif not v:assert s[name]=='-inf'
            else:assert abs(float(s[name])-(math.log(v)-math.log(u))/(math.log(q)-math.log(p)))<1e-8
        check('lower',xhi,ylo)
        check('upper',xlo,yhi)
        if s['slope']:check('slope',x,y)
    assert not want
    print('PASS independently inverted slope intervals',len(slopes),flush=True)


def audit():
    boundaries()
    primary=data('rates')
    raw(primary)
    index={key(r):r for r in primary}
    assert len(index)==len(primary)==3556
    rows=data('all_matched')+data('marks_matched')+data('residue_matched')
    assert {key(r)for r in rows}==set(index)
    for r in rows:
        s=index[key(r)]
        assert r['block_failures']==s['failures'] and r['block_shots']==s['shots']
        c=int(r['copies'])
        assert c*int(s['k'])==int(r['K']) and c*int(s['physical'])==int(r['hardware'])
        assert int(r['hardware'])*int(s['ticks'])==int(r['qubit_ticks'])
        assert abs((1-float(r['P_any']))-(1-int(s['failures'])/int(s['shots']))**c)<1e-12
        check_row(s,r,c,True)
    print('PASS matched-rate transformations',len(rows),flush=True)
    verify_slopes(data('all_matched')+data('residue_matched'),data('slopes'))
    verify_slopes(data('marks_matched'),data('marks_slopes'))
    for name,N in [('fixed_comparison',120),('marks_comparison',24)]:
        cases=data(name)
        assert len(cases)==len(set(map(key,cases)))==N
        h=[];n=[];a=[];b=[]
        for r in cases:
            s=index[key(r)]
            assert int(s['rounds'])==int(s['d_circ'])
            c,rem=divmod(int(r['K']),int(s['k']))
            assert rem==0 and float(r['p'])==.003
            h.append(int(s['failures']));n.append(int(s['shots']))
            a.append(block(r['simultaneous_low'],s['rounds'],c))
            b.append(block(r['simultaneous_high'],s['rounds'],c))
        e=check_tails(h,n,a,b,.05/N)
        print('PASS simultaneous intervals',name,N,'maximum tail residual',e,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions for verification')
    if 'pilot' in sys.argv:
        boundaries()
        raw(data('pilot'))
    else:audit()
