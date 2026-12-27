"""Conservative polynomial Bernstein lower bound on source vs candidate
oriented face-normal dot product, modeled linear geometry only."""
from pathlib import Path as P
import json,numpy as np,math,hashlib
W=P('recovery1228-0330/work/lat-exact');D=P('recovery1227-2130/work/actual-stock');J=lambda p:json.loads(p.read_text());H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
F=np.fromfile(D/'v59Lat-faces.bin','<u4').reshape(-1,3);X=np.fromfile(D/'v59Lat-rest.bin','<f4').reshape(-1,3).astype(float);rows=J(W/'2300-dense-repair-result.json')['rows'];q=[];y=[]
for r in rows:
 a=W/'dense-stock'/f'lat-{r["angle"]}.f32';b=W/r['file'];assert H(a)==r['stockSHA']and H(b)==r['sha'];q.append(np.fromfile(a,'<f4').reshape(-1,3).astype(float));y.append(np.fromfile(b,'<f4').reshape(-1,3).astype(float))
mask=np.any(np.array([(a!=b).any(1)for a,b in zip(q,y)]),axis=0);ids=np.flatnonzero(mask[F].any(1));f=F[ids]
def coeff(a,b):
 u=a[f[:,1]]-a[f[:,0]];v=a[f[:,2]]-a[f[:,0]];du=(b[f[:,1]]-b[f[:,0]])-u;dv=(b[f[:,2]]-b[f[:,0]])-v
 return [np.cross(u,v),np.cross(u,dv)+np.cross(du,v),np.cross(du,dv)]
norm=np.sum(coeff(X,X)[0]**2,axis=1);assert (norm>0).all()
def lower(b,depth=0):
 m=float(np.min(b))
 if m>1e-8:return m,True
 if depth>=16:return m,False
 l=[b[0]];r=[b[-1]]
 while len(b)>1:b=(b[:-1]+b[1:])*.5;l.append(b[0]);r.append(b[-1])
 a,A=lower(np.array(l),depth+1);c,C=lower(np.array(r[::-1]),depth+1);return min(a,c),A and C
out=[]
for i in range(len(rows)-1):
 a,b=coeff(q[i],q[i+1]),coeff(y[i],y[i+1]);c=np.zeros((len(ids),5))
 for k in range(3):
  for l in range(3):c[:,k+l]+=np.einsum('ij,ij->i',a[k],b[l])/norm
 h=np.zeros_like(c)
 for k in range(5):
  for j in range(k+1):h[:,k]+=math.comb(k,j)/math.comb(4,j)*c[:,j]
 z=[lower(x)for x in h];r=dict(lo=rows[i]['angle'],hi=rows[i+1]['angle'],minNormalizedDotLowerBound=min(x[0]for x in z),unresolved=[int(ids[k])for k,x in enumerate(z)if not x[1]])
 r['passing']=not r['unresolved'];out.append(r);print(r,flush=True)
(W/'oriented-normal-intervals.json').write_text(json.dumps(dict(scope=__doc__,affectedFaces=len(ids),allCertified=all(x['passing']for x in out),rows=out,releaseReady=False),indent=2))
