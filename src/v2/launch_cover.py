import cloud,watch,json
tag='coverL'
files=[f'src/v2/{f}' for f in ['masks.py','mask_expand.py','mask_search.c','cover_lifts.py']]
cmd='gcc -O3 -march=native -pthread /tmp/mask_search.c -o /tmp/ms; python3 /tmp/cover_lifts.py > /tmp/input; /tmp/ms < /tmp/input > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"'
r=json.load(open(cloud.ROOT/'cover5a/manifest.json'))['runId']
assert len(cloud.payload(files,cmd))<=8192
cloud.start(tag,files,cmd,minutes=45,reduce=cloud.zipped(['hits.txt','budget.txt']),memory=2,extra=['--in',r])
watch.fetch(tag)
