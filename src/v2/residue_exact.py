"""Unhinted solves only for the residual unflagged orders passing the cuts."""
from symmetric_order import *
from concurrent.futures import ThreadPoolExecutor as Pool
def survivors(n,p,force,sym):
    path=DIR/n/'refine'/f'p{p}_{force}_{sym}.json'
    cnf=system(n,p,base(n),force)
    if sym:cnf+=relation(n,p)
    with Solver(name='cadical195',bootstrap_with=cnf)as s:
        for j,t in enumerate(read(path)):
            if s.solve(assumptions=[11*i+x+1 for i,row in enumerate(t)for x in row]):
                yield j,t
def test(p,force,sym,order):
    jobs=[]
    for j,opt in survivors(PEAK,p,force,sym):
        if j not in order:continue
        print('full search',p,force,sym,j,'X'+sha256(json.dumps(opt).encode()).hexdigest()[:18],flush=True)
        jobs.append((PEAK,'X',p,opt))
    with Pool(3)as pool:list(pool.map(solve_opt,jobs))
if __name__=='__main__':
    p,f,s,*j=map(int,sys.argv[1:])
    test(p,f,s,j)
