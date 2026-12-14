"""Parallel-edge completion tests at the fixed-k=4 distance cutoffs."""
import parallel_run,sys
shelf=[132,150,168,180,192,228,240,264,288,336,360,396,420]
def need(n):return 12+sum(n>=u for u in shelf)
def cases():
    for L in range(17,36):
        yield 'a6_5',L,need(12*L),0,1
if __name__=='__main__':
    if 'launch'in sys.argv:parallel_run.launch('four_lower',cases(),cap=2200)
