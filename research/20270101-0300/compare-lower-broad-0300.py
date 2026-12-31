"""Same measured135° exact raw-candidate neighbor parent sets against
source-conforming display LOD; never count a removed old overlap
without checking newly source-separated contacts."""
from pathlib import Path
import json,gzip,sys
G=Path('../grid0300');B=G;base,tag=sys.argv[1:3];angle=float(sys.argv[3]);r0=json.load(open(B/(base+'-audit0100.json')));r1=json.load(open(G/(tag+'-audit0100.json')));a={x['key']:x for x in r0['rows']if angle in x['angles']};b={x['key']:x for x in r1['rows']};assert a.keys()==b.keys();rows=[]
def pairs(g,t,k):
 r=json.load(gzip.open(g/(t+'-actual-audit')/(k+'-ledger.json.gz'),'rt'));return {(v['parentA'],v['parentB'])for v in r['witnesses']}
for k in a:
 x=pairs(B,base,k);y=pairs(G,tag,k);assert len(x)==a[k]['newSourceSeparatedParentPairs']and len(y)==b[k]['newSourceSeparatedParentPairs'];assert a[k]['positionBSHA']==b[k]['positionBSHA']or k=='self'
 rows.append(dict(key=k,before=len(x),after=len(y),added=len(y-x),removed=len(x-y),unresolved=b[k]['unresolved'],addedPairs=sorted(y-x),removedPairs=sorted(x-y)))
q=dict(scope=__doc__,base=base,tag=tag,rows=rows,added=sum(x['added']for x in rows),removed=sum(x['removed']for x in rows),priorExternal=sum(x['before']for x in rows if x['key']!='self'),candidateExternal=sum(x['after']for x in rows if x['key']!='self'),unresolved=sum(x['unresolved']for x in rows),releaseReady=False);(G/(tag+'-pairdiff0300.json')).write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='rows'})
