"""Compare exact original-source-separated parent identities at same rig.
Existing pair contacts not treated as release proof."""
from pathlib import Path
import json,gzip,sys
G=Path('../grid0400');rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 b=f'deltoid-humerus-base-{k}0400';t=f'deltoid-humerus-clearance-b-{k}0400';old=json.load(open(G/(b+'-audit0100.json')));new=json.load(open(G/(t+'-audit0100.json')));a={x['key']:x for x in old['rows']};c={x['key']:x for x in new['rows']};assert a.keys()==c.keys()
 for key in a:
  def pairs(tag):
   z=json.load(gzip.open(G/(tag+'-actual-audit')/(key+'-ledger.json.gz'),'rt'));return {(x['parentA'],x['parentB'])for x in z['witnesses']}
  p,q=pairs(b),pairs(t);assert len(p)==a[key]['newSourceSeparatedParentPairs']and len(q)==c[key]['newSourceSeparatedParentPairs']
  row=dict(muscle=k,neighbor=key,old=len(p),new=len(q),added=sorted(q-p),removed=sorted(p-q),unresolved=c[key]['unresolved']);rows.append(row)
  if row['added']or row['removed']or row['unresolved']:print(row)
out=dict(scope=__doc__,rows=rows,totalBefore=sum(r['old']for r in rows),totalAfter=sum(r['new']for r in rows),totalNew=sum(len(r['added'])for r in rows),totalRemoved=sum(len(r['removed'])for r in rows),unresolved=sum(r['unresolved']for r in rows),releaseReady=False);(G/'deltoid-humerus-clearance-b-contact-diff0400.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='rows'})
