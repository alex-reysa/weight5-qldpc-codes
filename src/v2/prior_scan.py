"""Compare all choices of the third perfect matching on each cubic half."""
from hook_scan import *
def jobs2():
    for name in ('prior192','prior240','prior288','ibm_144_12_12','clp_320_8_16'):
        for j in range(3):
            for k in 'XZ':
                yield name,'lr',j,[j if k=='X' else 2,j if k=='Z' else 0],k
if __name__=='__main__':
    with ThreadPoolExecutor(6) as pool:list(pool.map(run,jobs2()))
