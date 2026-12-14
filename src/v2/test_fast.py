from cloud import *
from retrieve import download
tag=sys.argv[1] if len(sys.argv)>1 else 'fastpilot'
dest=ROOT/tag
def run():
 files=['src/v2/'+f for f in ['packed_bp.c','decoder_fast.py','venv.sh','check_bp.py']]
 cmd='gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/packed_bp.c -o /tmp/bp.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/check_bp.py'
 r=start(tag,files,cmd,points=0,width=1,minutes=30,memory=4)
 with (dest/'report.log').open('w') as fp:subprocess.run(['xiper','run','--attach',r],stdout=fp)
 download(tag,r)
if __name__=='__main__':run()
