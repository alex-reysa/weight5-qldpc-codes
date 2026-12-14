"""Progressive QEDist tests of unflagged high-period schedules."""
from symmetric_order import *
from concurrent.futures import ThreadPoolExecutor as Pool
def trial(p,force,j,secs):
    n=PEAK;k='X';path=DIR/n/'refine'/f'p{p}_{force}_1.json'
    opt=read(path)[j]
    print('checking',p,j,'cycle',force,flush=True)
    q=candidate(n,k,p,opt,secs)
    print('evaluated',p,j,'cycle',force,'witness',q['d'],'lb',q['proof'].get('distance_lower_bound'),'nodes',q['proof'].get('nodes'),flush=True)
    return q
def test(p=11,secs=130):
    with Pool(3)as pool:list(pool.map(lambda x:trial(p,x[0],x[1],secs),[(1,0),(0,0),(1,8)]))
if __name__=='__main__':test(*map(int,sys.argv[1:]))
