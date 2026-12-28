"""Topology-preserving render surface lifted from immutable current cluster motion.
Raw exact vertices in each fixed cluster are retained, transformed by its original
rigid anchor; virtual original centroid stays fixed. Research diagnostic, not a
production binding, clinical or release pass."""
import json,hashlib,base64,gzip
import numpy as np
from pathlib import Path as P
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
D=P('recovery1229-0430/p53');R=json.load(open(D/'receipt.json'));M=json.load(open('recovery1229-0500/muscle-map.json'));AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');OUT=P('recovery1229-0500/raw-lift');OUT.mkdir(exist_ok=True);s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def read(r,k,t):
 f=r[k];b=(D/f['file']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,t)
def q(a):return [float(x)for x in np.quantile(a,[0,.01,.05,.5,.95,.99,1])]if len(a)else []
def area(X,F):return np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)
def norm(v):return np.linalg.norm(v,axis=-1)
def edges(F):return np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def volume(X,F):
 Y=X-X.mean(0);return float(np.einsum('ij,ij->i',Y[F[:,0]],np.cross(Y[F[:,1]],Y[F[:,2]])).sum()/6)
def rigid(x,a):return Rotation.from_quat(a['q']).apply(x-np.array(a['rest'])/s)+np.array(a['p'])/s
def shape(X,Y,F):
 A=area(X,F);a=area(Y,F)/np.maximum(A,1e-20);E=edges(F);er=norm(Y[E[:,0]]-Y[E[:,1]])/np.maximum(norm(X[E[:,0]]-X[E[:,1]]),1e-20)
 return {'faces':len(F),'areaBad':int(((a<.5)|(a>2)).sum()),'areaBadFrac':float(((a<.5)|(a>2)).mean()),'ratio':q(a),'edgeBad':int(((er<.5)|(er>2)).sum()),'edgeRatio':q(er),'surfaceAreaRatio':float(area(Y,F).sum()/A.sum())}
def proj(X,m):
 t=np.c_[X*s,np.ones(len(X))]@np.array(m['pv']).reshape(4,4);return (.5+.5*t[:,0]/t[:,3])*m['camera']['w']
def rawmap(id,X):
 b=(AT/M[id]).read_bytes();dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);T=np.frombuffer(b,dt,offset=84)['v'];U,I,C=np.unique(T.reshape(-1,3),axis=0,return_inverse=True,return_counts=True);raw=np.c_[-(U[:,0].astype(float)+14),1.70/s+U[:,2].astype(float)-1341,U[:,1].astype(float)+72+.08/s]
 def key(x):
  x,y,z=map(float,x);p=[-(x+14)*s,1.70+(z-1341)*s,(y+72)*s+.08];return tuple(int(np.floor(k/s+.5))for k in p)
 lookup={}
 for x in T.reshape(-1,3):
  k=key(x)
  if k not in lookup:lookup[k]=len(lookup)
 assert len(lookup)==len(X);idx=np.array([lookup[key(x)]for x in U]);sumX=np.zeros_like(X);count=np.zeros(len(X));np.add.at(sumX,idx,raw*C[:,None]);np.add.at(count,idx,C)
 assert norm(sumX/count[:,None]-X).max()<.0001
 return raw,I.reshape(-1,3),idx,C,count
rows=[];payload=[]
for baseId,folder in [('v60DeltPost',P('recovery1229-0500/link-candidates')),('v60PecAbd',P('recovery1229-0500/link-candidates-more'))]:
 p=folder/f'{baseId}-link.npz'
 if not p.exists():continue
 z=np.load(p);Z=z['positionsMm'];G=z['faces'].astype(int);rawIds=z['rawIndices'];idx=z['clusterIndices'].astype(int)
 for pose in R['source']:
  e=pose['elev'];r=next(x for x in pose['rows']if x['id']==baseId);X=read(r,'rest','<f4').reshape(-1,3).astype(float)/s;Y=read(r,'positions','<f4').reshape(-1,3).astype(float)/s;F=read(r,'faces','<u4').reshape(-1,3).astype(int);w=read(r,'weights','<f4').astype(float);pin=(w==0)|(w==1);raw,rawF,mapping,C,cnt=rawmap(baseId,X);assert np.array_equal(mapping[rawIds],idx) and np.array_equal(raw[rawIds],Z)
  # Actual fixed cluster group retained in its entirety, not just replacement centroid.
  assert np.isin(np.flatnonzero(pin[mapping]),rawIds).all()
  m=pose['meta'];b=m['bones']['humerus'];a=m['bones']['scapula']if baseId=='v60DeltPost'else {'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
  qa=np.array(a['q']);qb=np.array(b['q']);qb=qb*(-1 if qa@qb<0 else 1);qr=(1-w[:,None])*qa+w[:,None]*qb;qr/=norm(qr)[:,None];rot=Rotation.from_quat(qr).as_matrix()
  # Graph-local affine derivatives for sub-cluster offsets. No global nearest-layer jump.
  E=edges(F);adj=[set()for _ in X]
  for j,k in E:adj[j].add(int(k));adj[k].add(int(j))
  aff=rot.copy();cond=[]
  used=np.unique(idx)
  for j in used:
   if pin[j]:continue
   ns=set(adj[j]);ns.update(k for v in list(ns)for k in adj[v] if k!=j);ns.discard(j)
   if len(ns)<3:continue
   jj=np.array(sorted(ns));xx=X[jj]-X[j];yy=Y[jj]-Y[j];dist=norm(xx);keep=np.argsort(dist)[:24];xx=xx[keep];yy=yy[keep];dist=dist[keep];v=1/(.25+dist*dist);K=xx.T@(xx*v[:,None]);reg=max(.01*np.trace(K)/3,.015);A=yy.T@(xx*v[:,None])+reg*rot[j];aff[j]=A@np.linalg.inv(K+reg*np.eye(3));cond.append(np.linalg.cond(K+reg*np.eye(3)))
  row={'id':baseId,'elev':e,'plane':m['fullPose']['plane'],'rawTopologySha':H(p.read_bytes()),'stock':shape(X,Y,F),'fixedClusterCount':int(pin.sum()),'fixedRawRetained':int(pin[idx].sum()),'stockExtentPx':float(proj(Y,m).min()),'variants':[]}
  for name,A in [('rigid-subcluster',rot),('graph-local-affine',aff)]:
   Q=Y[idx]+np.einsum('nij,nj->ni',A[idx],Z-X[idx]);Q[w[idx]==0]=rigid(Z[w[idx]==0],a);Q[w[idx]==1]=rigid(Z[w[idx]==1],b)
   fixed=np.zeros_like(X);np.add.at(fixed,idx[pin[idx]],Q[pin[idx]]*C[rawIds[pin[idx]],None]);centerErr=norm(fixed[pin]/cnt[pin,None]-Y[pin])
   # Quantize exactly to normal renderer world Float32.
   rawbytes=(Q*s).astype('<f4').tobytes();Z32=np.frombuffer(rawbytes,'<f4').reshape(-1,3).astype(float)/s;v=shape(Z,Z32,G);v.update(name=name,centroidFixedMaxErrorMm=float(centerErr.max())if len(centerErr)else 0,fixedRawRigidMaxErrorMm=float(norm(Z32[pin[idx]]-Q[pin[idx]]).max())if pin[idx].any()else 0,projectionExtentPx=float(proj(Z32,m).min()),extentChangePx=float(proj(Z32,m).min()-proj(Y,m).min()),closedSignedVolumeRatio=float(volume(Z32,G)/volume(Z,G)),poseSha=H(rawbytes),affineCond=q(np.asarray(cond)))
   row['variants'].append(v)
   if e in [93,101] and name=='graph-local-affine':
    posfile=OUT/f'{baseId}-{e}-lift.f32';posfile.write_bytes(rawbytes)
    rawface=G.astype('<u4').tobytes();payload.append({'id':baseId,'elev':e,'plane':53,'baseSha':r['positions']['sha'],'baseFacesSha':r['faces']['sha'],'baseRestSha':r['rest']['sha'],'baseWeightsSha':r['weights']['sha'],'positionsB64':base64.b64encode(rawbytes).decode(),'positionsSha':H(rawbytes),'facesB64':base64.b64encode(rawface).decode(),'facesSha':H(rawface),'vertices':len(Z),'triangles':len(G),'fixedRawCount':int(pin[idx].sum()),'centroidFixedErrorMm':v['centroidFixedMaxErrorMm']})
  print(baseId,e,'stock',row['stock']['areaBadFrac'],'lift',[(v['name'],round(v['areaBadFrac'],4),round(v['centroidFixedMaxErrorMm'],6),round(v['extentChangePx'],3),round(v['closedSignedVolumeRatio'],3))for v in row['variants']],flush=True);rows.append(row)
(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)>=5,'releaseReady':False},indent=2))
(OUT/'render-payload.json.gz').write_bytes(gzip.compress(json.dumps({'scope':__doc__,'rows':payload},separators=(',',':')).encode(),mtime=0))
