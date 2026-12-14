"""Repeat only missing/cancelled shard 3 of the exploratory K4 traversal."""
from cloud import *
from retrieve import download
def restore():
    base=Path('results/v2/search/csp1');tag='csp1_3'
    files=['src/v2/constraint.c',base/'expand.h',base/'run.sh']
    job=json.load(open(ROOT/'csp1/job.json'))
    assert all(hashlib.sha256(Path(f).read_bytes()).hexdigest()==job['files'][str(f)] for f in files)
    command='export XIPER_SHARD_INDEX=3 XIPER_SHARD_TOTAL=16; sh /tmp/run.sh; cd "$XIPER_RUN_OUT"; for f in hits.txt budget.txt; do gzip -cn "$f" | base64 -w 512 > "$f.b64"; done'
    rid=start(tag,files,command,points=0,width=1,minutes=15,memory=2)
    subprocess.run(['xiper','run','--attach',rid],stdout=open(ROOT/tag/'report.log','w'))
    download(tag,rid,['hits.txt.b64','budget.txt.b64'])
if __name__=='__main__':restore()
