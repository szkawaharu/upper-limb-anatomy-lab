"""Exact finite-field rank lower bound of the same original static proxy
barycentric equations in canonical source coordinates. A full-column
rank witness proves the corresponding identity nodes are forced even
without the stronger explicit freeze, for this H12 basis only. Not a
new assignment or anatomy claim."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
O=Path('../grid1300');P=O/'serratus';z=np.load(O/'serratus-canonical-chart-h12.npz');static=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);cache=O/'serratus-h12-integer-bary1300.json.gz';r=json.load(open(O/'serratus-h12-integer-receipt1300.json'));H=lambda b:hashlib.sha256(b).hexdigest();b=cache.read_bytes();raw=gzip.decompress(b);assert H(b)==r['cacheSHA']and H(raw)==r['rawSHA'];w=json.loads(raw);assert len(w)>=len(static)
nodes=sorted({int(k)for i in np.flatnonzero(static)for k,v in zip(w[i][:4],w[i][4:8])if v});locked=sorted(z['staticNodes'].tolist());print('exact support',len(nodes),'explicit lock',len(locked),'difference',len(set(nodes)^set(locked)),flush=True)
# Common denominator row scaling is invertible over Q; only integer
# numerators used for rank. Full rank modulo a prime implies the same
# integer minor nonzero over Q without floating conditioning.
index={k:i for i,k in enumerate(nodes)};rows=[]
for i in np.flatnonzero(static):
 a=w[i];assert sum(a[4:8])==a[8]and min(a[4:8])>=0
 v={index[k]:int(x)for k,x in zip(a[:4],a[4:8])if x};rows.append((int(i),v))
rows.sort(key=lambda x:(len(x[1]),x[0]))
def rank(p):
 basis={};selected=[];product=1
 for i,row in rows:
  u={k:v%p for k,v in row.items()if v%p}
  while u:
   k=min(u);v=u[k]
   if k not in basis:
    product=product*v%p;iv=pow(v,-1,p);basis[k]={j:x*iv%p for j,x in u.items()};selected.append({'rawIndex':i,'pivotColumn':k,'pivotNode':nodes[k],'pivotModPrime':v});break
   for j,x in basis[k].items():
    a=(u.get(j,0)-v*x)%p
    if a:u[j]=a
    elif j in u:del u[j]
  if len(basis)==len(nodes):break
 return {'prime':p,'rank':len(basis),'pivotProductModPrime':product,'selectedRows':selected,'nonpivotNodes':[nodes[i]for i in range(len(nodes))if i not in basis]}
a=rank(2147483647);b=rank(1000000007);print('ranks',a['rank'],b['rank'],'columns',len(nodes),flush=True);out={'scope':__doc__,'staticRawCount':int(static.sum()),'exactSupportCount':len(nodes),'explicitStaticNodes':len(locked),'sameSupport':nodes==locked,'exactSupportNodes':nodes,'extraExplicitNodes':sorted(set(locked)-set(nodes)),'missingExplicitNodes':sorted(set(nodes)-set(locked)),'checks':[a,b],'fullRankProved':a['rank']==len(nodes)or b['rank']==len(nodes),'fieldIdentityOnlyForStaticSupport':True,'releaseReady':False};(Path('../grid1330')/'static-row-rank1330.json').write_text(json.dumps(out,indent=2))
