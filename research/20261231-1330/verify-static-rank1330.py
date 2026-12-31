"""Independent dense modular determinant of each selected static-row
minor from prior sparse exact rank certificate. Numeric source geometry
is not redefined; the integer coefficient rows are exact rational
canonical barycentric numerator rows. Nonzero determinant in finite
prime field proves nonzero integer determinant."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
O=Path('../grid1300');D=Path('../grid1330');r=json.load(open(D/'static-row-rank1330.json'));q=json.load(open(O/'serratus-h12-integer-receipt1300.json'));raw=gzip.decompress((O/'serratus-h12-integer-bary1300.json.gz').read_bytes());assert hashlib.sha256(raw).hexdigest()==q['rawSHA'];w=json.loads(raw);n=len(r['exactSupportNodes']);L={k:i for i,k in enumerate(r['exactSupportNodes'])};static=np.fromfile(O/'serratus/proxyStatic.bin','u1').astype(bool);checks=[]
for a in r['checks']:
 p=a['prime'];selected=[x['rawIndex']for x in a['selectedRows']];assert len(selected)==n==a['rank'] and len(set(selected))==n and static[selected].all()
 A=np.zeros((n,n),np.int64)
 for i,j in enumerate(selected):
  z=w[j]
  for k,v in zip(z[:4],z[4:8]):
   if v:A[i,L[k]]=v%p
 det=1;swaps=0
 for k in range(n):
  rr=np.flatnonzero(A[k:,k]);assert len(rr)>0;k0=k+int(rr[0])
  if k0!=k:A[[k,k0]]=A[[k0,k]];swaps+=1;det=-det%p
  x=int(A[k,k]);det=det*x%p;inv=pow(x,-1,p);A[k,k:]=A[k,k:]*inv%p
  # safe because (p-1)^2 < 2^63 for both primes.
  v=A[k+1:,k].copy();A[k+1:,k:]=(A[k+1:,k:]-v[:,None]*A[k,k:][None,:])%p
 assert det!=0 and np.all(np.tril(A,-1)==0)
 checks.append({'prime':p,'columns':n,'selectedStaticRows':len(selected),'denseDeterminantModPrime':det,'rowSwaps':swaps,'nonzero':True})
 print(checks[-1],flush=True)
(D/'verify-static-rank1330.json').write_text(json.dumps({'scope':__doc__,'checks':checks,'fullRankIndependentlyVerified':True,'releaseReady':False},indent=2))
