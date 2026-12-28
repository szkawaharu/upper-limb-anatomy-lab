"""Original BodyParts3D STL topology versus exact production cluster parser.
Compare independently topology-preserving decimations as research, not a binding
or release replacement. Original mesh bytes, current pins, and normal code untouched."""
import json,hashlib,struct
import numpy as np
from pathlib import Path as P
D=P('recovery1229-0430/p53');R=json.load(open(D/'receipt.json'));M=json.load(open('recovery1229-0500/muscle-map.json'));AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
H=lambda b:hashlib.sha256(b).hexdigest();scale=.00555
def raw(path):
 b=path.read_bytes();n=struct.unpack_from('<I',b,80)[0];assert len(b)==84+50*n;dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);return b,np.frombuffer(b,dt,offset=84,count=n)['v']
def topology(V,F):
 F=np.asarray(F).reshape(-1,3);E,C=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0,return_counts=True);du=np.unique(np.sort(F,axis=1),axis=0,return_counts=True)[1]
 return dict(vertices=len(V),faces=len(F),boundaryEdges=int((C==1).sum()),nonManifoldEdges=int((C>2).sum()),duplicateFaces=int((du-1).sum()),degenerateIndexFaces=int((np.diff(np.sort(F,axis=1),axis=1)==0).any(1).sum()),euler=int(len(np.unique(F))-len(E)+len(F)),usedVertices=len(np.unique(F)))
def cluster(tr,grid):
 lookup={};v=[];count=[];f=[];seen=set()
 for tri in tr:
  idx=[]
  for a in tri:
   x,y,z=map(float,a);p=[-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08]
   key=tuple(int(np.floor(k/grid+.5))for k in p)
   if key not in lookup:n=len(v);lookup[key]=n;v.append(p);count.append(1)
   else:
    n=lookup[key];count[n]+=1;c=count[n];v[n]=[a+(b-a)/c for a,b in zip(v[n],p)]
   idx.append(n)
  if len(set(idx))!=3:continue
  k=tuple(sorted(idx))
  if k not in seen:seen.add(k);f.append(idx)
 return np.asarray(v,'<f4'),np.asarray(f,'<u4')
def read(r,k,t):
 z=r[k];b=(D/z['file']).read_bytes();assert H(b)==z['sha'];return np.frombuffer(b,t)
out=[]
for r in R['source'][0]['rows']:
 id=r['id'];path=AT/M[id];b,tr=raw(path);U,I=np.unique(tr.reshape(-1,3),axis=0,return_inverse=True);F=I.reshape(-1,3);X=read(r,'rest','<f4').reshape(-1,3);G=read(r,'faces','<u4').reshape(-1,3)
 row={'id':id,'file':path.name,'rawSha256':H(b),'rawGitBlobSha1':hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest(),'raw':topology(U,F),'runtime':topology(X,G),'gridMm':1.5 if id in ['v58Serratus','v59Lat']else 1.,'runtimeRestSha':r['rest']['sha'],'runtimeFacesSha':r['faces']['sha']}
 if id in ['v60PecAbd','v60DeltPost','v60DeltMid','v59TrapUpper']:
  V,C=cluster(tr,scale*row['gridMm']);row['replicatedCluster']=topology(V,C);row['replicatedRestSha']=H(V.tobytes());row['replicatedFacesSha']=H(C.tobytes());row['exactRuntimeRest']=bool(np.array_equal(V,X));row['exactRuntimeFaces']=bool(np.array_equal(C,G));row['maxRestErrorMm']=float(np.linalg.norm(V.astype(float)-X.astype(float),axis=1).max()/scale) if len(V)==len(X)else None
 out.append(row);print(id,'raw',row['raw'],'runtime',row['runtime'],'exact',row.get('exactRuntimeRest'),row.get('exactRuntimeFaces'),flush=True)
P('recovery1229-0500/p53-raw-topology.json').write_text(json.dumps({'scope':__doc__,'rows':out,'complete':len(out)==17,'releaseReady':False},indent=2))
