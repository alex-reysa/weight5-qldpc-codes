"""An endpoint trial on the Fano support near the scalar bound."""
import sys,time
from bound_classes import enumerate_tuples,instance
from endpoint_learn import *
from codes import read,put
TARGETS=[(19,17),(20,18),(21,18),(22,18),(18,16),(17,16),(16,15),(15,14),(14,14),(13,13),(12,12),(21,17),(20,17)]
def base(L,g):
    file=D/f'Fano{L}_{g}.json'
    if file.exists():return read(file)
    t=time.monotonic()
    rows=enumerate_tuples(7,L,g)
    put(file,rows)
    print(L,g,len(rows),round(time.monotonic()-t,2),flush=True)
    return rows
if __name__=='__main__':
    for L,g in TARGETS:base(L,g)
