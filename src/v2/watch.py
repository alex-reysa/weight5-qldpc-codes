"""Attach to one sweep and secure its result without mixing scopes."""
from cloud import *
from retrieve import call,download
import time
def fetch(tag):
    project()
    from secure import valid,secure
    d=ROOT/tag
    scope=(d/'scope.txt').read_text().strip()
    if not scope.startswith('scope-'):raise ValueError('use retrieve for single runs')
    if valid(tag):return
    for j in range(6):
        with open(d/'report.log','a') as out:
            p=subprocess.run(['xiper','run','--attach',scope],stdout=out,stderr=subprocess.STDOUT)
        print(scope,'status',p.returncode,flush=True)
        if valid(tag):return
        tail=(d/'report.log').read_text()[-360:]
        if not p.returncode or '429' not in tail:break
        time.sleep(min(120,10*2**j))
    info=json.loads((d/'job.json').read_text())
    cmd=info['cmd'];red=cmd[cmd.index('--reduce')+1]
    candidates=call('list','--state','completed','--limit',50)['runs']
    for r in candidates:
        if red.startswith(r['command'].rstrip('…')) and r['result']=='passed':
            first=call('read',r['number'],'--out','out/index.json','--lines',2)['output']['lines']
            if '"'+scope+'"' not in ' '.join(first):continue
            secure(r['number'])
            assert valid(tag)
            return
    print(tail)
    raise RuntimeError('Reducer not found for '+scope)
if __name__=='__main__':fetch(sys.argv[1])
