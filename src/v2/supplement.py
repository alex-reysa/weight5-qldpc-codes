from series import *
EXTRA=['qc_400_8_19','prior264']
def extra_grid():return panel(EXTRA[:1],EXTRA[1:],[19])
def allgrid():return grid()+extra_grid()
if __name__=='__main__':
    if sys.argv[1]=='stage':prepare('bp64b',HEAD+PRIOR+EXTRA[:1])
    if sys.argv[1]=='pilot':
        rows=list(jobs('curves2',extra_grid(),lambda n,s,*args:8192 if s=='rot' else 4096))
        launch('curves2','bp64b',rows)
