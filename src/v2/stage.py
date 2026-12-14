"""Ship a source bundle in indexed point chunks, then use the verified reduction
as a read-only input to sweeps. Keeps every command under 8192 characters.
"""
from cloud import *
from watch import fetch
def stage(tag,files,command):
    project()
    d=ROOT/tag;d.mkdir(parents=True,exist_ok=True)
    msg=payload(files,command)+'\n';h=hashlib.sha256(msg.encode()).hexdigest()
    content=base64.b64encode(zlib.compress(msg.encode(),9)).decode()
    (d/'bundle.sh').write_text(msg)
    (d/'manifest-input.json').write_text(json.dumps(dict(digest=h,files={str(p):hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in files}),indent=1))
    (d/'points').write_text(''.join(f'{i//3250:04d} {content[i:i+3250]}\n' for i in range(0,len(content),3250)))
    rd='''set -eu; cp "$XIPER_RUN_IN/index.json" "$XIPER_RUN_OUT/index.json"; cp "$XIPER_RUN_IN"/*/part-* /tmp/; cat /tmp/part-* | python3 -c 'import sys,zlib,base64;sys.stdout.buffer.write(zlib.decompress(base64.b64decode(sys.stdin.read())))' > "$XIPER_RUN_OUT/bundle.sh"; echo "'''+h+'''  $XIPER_RUN_OUT/bundle.sh" | sha256sum -c -'''
    cmd='set -- $XIPER_POINT; printf "%s" "$2" > "$XIPER_RUN_OUT/part-$1"'
    start(tag,[],cmd,d/'points',minutes=10,threads=1,memory=2,reduce=rd)
    fetch(tag)
    assert (d/'out/bundle.sh').read_bytes()==(d/'bundle.sh').read_bytes()
    return json.load(open(d/'manifest.json'))['runId']
def use(tag):
    d=ROOT/tag
    src=json.load(open(d/'manifest-input.json'))
    assert hashlib.sha256((d/'out/bundle.sh').read_bytes()).hexdigest()==src['digest']
    return json.load(open(d/'manifest.json'))['runId'],'echo "'+src['digest']+'  $XIPER_RUN_IN/0/bundle.sh" | sha256sum -c -; sh "$XIPER_RUN_IN/0/bundle.sh"'
