"""Report the project-local running and pending run numbers."""
from retrieve import call,project
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
def show(state):
    jobs=call('list','--state',state,'--limit',50)['runs']
    if state=='completed':jobs=[j for j in jobs if 'index.json' in j['command']]
    print(state,[v['number'] for v in jobs],flush=True)
if __name__=='__main__':
    project()
    with ThreadPoolExecutor(3)as pool:list(pool.map(show,('completed','running','queued')))
