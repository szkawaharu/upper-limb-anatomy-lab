"""Exact actual displayed parent-set comparison, all three measured rigs."""
from pathlib import Path
import json,gzip,sys
G=Path('../grid0100');base,tag=sys.argv[1:3];a=json.load(open(G/(base+'-audit0100.json')));b=json.load(open(G/(tag+'-audit0100.json')));rows=[]
assert len(a['rows'])==len(b['rows'])
for r,q in zip(a['rows'],b['rows']):
 assert r['key']==q['key'] and r['positionBSHA']==q['positionBSHA']or r['key']==q['key']=='self'
 key=q['key']
 def ids(t):return {(x['parentA'],x['parentB'])for x in json.load(gzip.open(G/(t+'-actual-audit')/(key+'-ledger.json.gz')))['witnesses']}
 A,B=ids(base),ids(tag)
 if A or B:rows.append(dict(key=key,muscle=q['B'],angles=q['angles'],before=len(A),after=len(B),added=len(B-A),removed=len(A-B),addedPairs=sorted(B-A),removedPairs=sorted(A-B)))
out=dict(scope=__doc__,base=base,tag=tag,priorPerAngle=a['perAngle'],currentPerAngle=b['perAngle'],priorInternal=a['internal'],currentInternal=b['internal'],added=sum(r['added']for r in rows),removed=sum(r['removed']for r in rows),rows=rows,releaseReady=False);(G/(tag+'-pairdiff0100.json')).write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='rows'});print([{k:v for k,v in r.items()if 'Pairs'not in k}for r in rows])
