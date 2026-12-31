"""Compare exact source-separated parent identity sets by source muscle
and measured pose, not by candidate-dependent file hashes."""
from pathlib import Path
import json,gzip
G=Path('../grid0130');angles=[134.5+i/16 for i in range(9)]
base={'upper':'upper-actual-baseline0100','middle':'middle-high-a135-h4-1830-nestedguard-localbone1830-dense2'}
cand={'upper':'upper-contact-h3-bidirectional-b0130','middle':'middle-trap-localh2-depth-edges0100'}
def read(tag):
 q=json.load(open(G/(tag+'-audit0100.json')));p=G/(tag+'-actual-audit');out={a:set()for a in angles};internal=set();u={a:0 for a in angles}
 for row in q['rows']:
  r=json.load(gzip.open(p/(row['key']+'-ledger.json.gz')));v={(r['B'],x['parentA'],x['parentB'])for x in r['witnesses']}
  if row['key']=='self':internal=v;continue
  for a in r['angles']:out[a]|=v;u[a]+=r['unresolved']
 return out,internal,u
result=[]
for k in base:
 A,S,U=read(base[k]);B,T,V=read(cand[k]);rows=[]
 for a in angles:
  x=B[a]-A[a];y=A[a]-B[a];rows.append(dict(angle=a,base=len(A[a]),candidate=len(B[a]),added=len(x),removed=len(y),newPairs=sorted(x),removedPairs=sorted(y),baseUnresolved=U[a],candidateUnresolved=V[a]))
 result.append(dict(mover=k,base=base[k],candidate=cand[k],baseInternal=len(S),candidateInternal=len(T),rows=rows))
print([(r['mover'],[(x['angle'],x['base'],x['candidate'],x['added'],x['removed'])for x in r['rows']])for r in result])
(G/'nine-B-exact-comparison0130.json').write_text(json.dumps(dict(scope=__doc__,rows=result,releaseReady=False),indent=2))
