from parallel_run import *
def jobs():
    # The first row recovers two output bins truncated by parallelA.
    yield 'a9_28',22,22,0,1
    for L in range(16,22):yield 'a9_28',L,L,0,1
    yield 'a9_28',23,22,0,1
    for L in range(19,27):yield 'a8_4',L,(19 if L==19 else 21 if L==20 else 22 if L<=22 else 23 if L<=24 else 24),0,1
if __name__=='__main__':launch('parallelB',jobs(),cap=2000)
