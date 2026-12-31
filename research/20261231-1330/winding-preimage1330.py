"""Diagnose rare winding2 points in actual decoded LAT candidate. Under
strong monotone ideal ambient chart, invert each actual point to
original source and independently inspect original closed source winding.
This is numerical preimage attribution, not exact collision or medical
material double-cover claim."""
from pathlib import Path
import numpy as np,json,importlib.util,sys
def load(n,f):
 s=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
g=load('g','research/20261231-1000/component-grid1000.py');nd=load('nd','research/20261231-1330/native-depth1330.py');L=Path('../grid1200');O=Path('../grid1300');D=Path('../grid1330');N=len(np.fromfile(O/'serratus/canonicalSourceMm.bin','<f8'))//3
def inverse(field,target,start):
 lo=field['lo'];n=field['n'];h=float(field['step']);node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;Y=field['field'];x=np.asarray(start).copy()
 def get(x):
  j,w=g.weights(x[None],lo,n,h);j=j[0];w=w[0];v=w@Y[j];A=(node[j[1:]]-node[j[0]]).T;J=(Y[j[1:]]-Y[j[0]]).T@np.linalg.inv(A);return v,J
 for it in range(35):
  v,J=get(x);r=v-target;err=np.linalg.norm(r)
  if err<1e-10:return x,err,it
  d=np.linalg.solve(J,r)
  for j in range(25):
   p=np.clip(x-d*(.5**j),lo,lo+(n-1)*h);z,_=get(p)
   if np.linalg.norm(z-target)<err:x=p;break
  else:break
 v,_=get(x);return x,float(np.linalg.norm(v-target)),35
rows=[]
for mode in ['fixed','slide']:
 for stage in ['initial','symdepth','guideguard']:
  a=f'commoncoarsecover-{mode}-h12-p000-w5'if stage=='initial'else f'{stage}-native-serratus-{mode}-h12-lat';b='serratus-canonical-chart-h12'if stage=='initial'else f'{stage}-native-serratus-{mode}-h12-serratus';P=L/(a+'-part');Q=O/(b+'-part');field=np.load(L/(a+'.npz'));X=np.fromfile(P/f'{mode}-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/f'{mode}-faces.bin','<u4').reshape(-1,3);Y=np.fromfile(P/f'{mode}-decoded.bin','<f8').reshape(-1,3)/.00555;V=np.fromfile(Q/'serratus-decoded.bin','<f8').reshape(-1,3)[:N]/.00555
  with nd.Mesh(Y,F)as mesh:d,f,bary,flag,w=mesh.query(V)
  ix=np.flatnonzero(w>1);r=[];src=[]
  for i in ix:
   s=bary[i]@X[F[f[i]]];z,err,it=inverse(field,V[i],s);src.append(z);r.append({'rawSerratusIndex':int(i),'actualDepthMm':float(-d[i]),'actualWinding':int(w[i]),'inverseResidualMm':err,'iterations':it,'preimageMm':z.tolist()})
  if r:
   with nd.Mesh(X,F)as mesh:dd,ff,bb,fl,ww=mesh.query(np.array(src))
   for a,dist,flag0,w0 in zip(r,dd,fl,ww):a.update({'sourcePreimageSignedDepthMm':float(dist),'sourcePreimageWinding':int(w0),'sourceFlag':int(flag0)})
  q={'mode':mode,'stage':stage,'windingOverOne':len(r),'preimageSameWinding':sum(a['sourcePreimageWinding']==a['actualWinding']and a['inverseResidualMm']<1e-8 and a['sourceFlag']==0 for a in r),'maxDepthMm':max([a['actualDepthMm']for a in r],default=0),'witnesses':r};rows.append(q);print({k:v for k,v in q.items()if k!='witnesses'},flush=True)
(D/'winding-preimage1330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
