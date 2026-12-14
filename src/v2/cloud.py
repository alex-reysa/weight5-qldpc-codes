import os
"""Submit packed, named files on the research project's main ref. No git push or dirty upload."""
from pathlib import Path
from datetime import datetime,timezone
import base64,hashlib,json,subprocess,sys,shlex,zlib
PROJECT=os.environ.get("XIPER_PROJECT","")
ROOT=Path('results/xiper_downloads')
def project():
    if subprocess.check_output(['git','config','--local','xiper.project'],text=True).strip()!=PROJECT:raise SystemExit('wrong Xiper project')
def payload(files,command):
    inputs={Path(f).name:Path(f).read_bytes().decode('latin1') for f in files}
    assert len(inputs)==len(files)
    encoded=base64.b64encode(zlib.compress(json.dumps(inputs,ensure_ascii=False).encode(),9)).decode()
    code='import json,zlib,base64,pathlib;d=json.loads(zlib.decompress(base64.b64decode("'+encoded+'")));[pathlib.Path("/tmp",n).write_bytes(v.encode("latin1")) for n,v in d.items()]'
    return 'set -eu; python3 -c '+shlex.quote(code)+'; '+command
def start(tag,files,command,points=16,width=16,minutes=45,reduce=None,threads=4,memory=8,extra=()):
    project();dest=ROOT/tag;dest.mkdir(parents=True,exist_ok=True)
    if (dest/'scope.txt').exists():raise RuntimeError('already submitted')
    cmd=['xiper','run','--ref','main','--detach','--key','qldpc-v2-'+tag,'--threads',str(threads),'--memory',str(memory),'--minutes',str(minutes)]
    cmd.extend(extra)
    if points:
        cmd+=['--shards' if isinstance(points,int) else '--points',str(points),'--width',str(width)]
        if reduce:cmd+=['--reduce',reduce+' # v2-'+tag]
    msg=payload(files,command)
    params=dict(files={str(f):hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in files},command=command,cmd=cmd,bytes=len(msg),project=PROJECT,utc=datetime.now(timezone.utc).isoformat())
    (dest/'job.json').write_text(json.dumps(params,indent=2)+'\n')
    (dest/'source.z').write_bytes(zlib.compress(msg.encode(),9))
    print(tag,len(msg),'bytes',flush=True)
    p=subprocess.run(cmd+['--',msg],capture_output=True,text=True)
    print(p.stdout,p.stderr[:750],flush=True)
    if p.returncode:raise SystemExit(p.returncode)
    job=p.stdout.strip().splitlines()[-1]
    (dest/'scope.txt').write_text(job+'\n')
    with open('RESEARCH_LOG.md','a') as log:print(f"\n- {params['utc'][:19]} UTC · `{tag}` · Xiper `{job}` · {points} · width {width}, {threads} threads, {memory} GiB. [Launch record]({dest}/job.json)",file=log)
    return job
def concat(files):
    return 'set -eu; cp "$XIPER_RUN_IN/index.json" "$XIPER_RUN_OUT/index.json"; '+'; '.join('cat "$XIPER_RUN_IN"/*/'+f+' > "$XIPER_RUN_OUT/'+f+'"' for f in files)
if __name__=='__main__':
    t=sys.argv[1];start(t,['src/v2/quartet.c','src/v2/quartet.sh'],'sh /tmp/quartet.sh',f'results/v2/search/{t}.points',reduce=concat(['hits.jsonl','budget.txt']))
def zipped(files):
    return 'set -eu; cp "$XIPER_RUN_IN/index.json" "$XIPER_RUN_OUT/index.json"; '+'; '.join('cat "$XIPER_RUN_IN"/*/'+f+' | gzip -cn | base64 -w 512 > "$XIPER_RUN_OUT/'+f+'.b64"' for f in files)
