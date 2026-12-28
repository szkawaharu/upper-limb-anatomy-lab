"""Reconstruct raw topology candidate from exact original source and protected cluster map."""
import json,hashlib,base64,zipfile,io,os
from pathlib import Path
import numpy as np
R=Path('research');M=json.loads((R/'v077-20261229-0500-topology-manifest.json').read_text());H=lambda b:hashlib.sha256(b).hexdigest()
parts=[]
for p in M['parts']:
 b=(R/p['name']).read_bytes();assert len(b)==p['bytes'] and H(b)==p['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==M['sha256'];Z=zipfile.ZipFile(io.BytesIO(b));AT=Path(os.environ.get('ATLAS_CACHE','/tmp/upper-limb-atlas'));out=[]
cfg={'v60DeltPost':('FMA34684.stl','685c2c3b8e24b7a31e2274749b5306d96880420feb035ea4ecce5fb2d0993ac0'),'v60PecAbd':('FMA45874.stl','130109f109bac097eb5c710b7e34cb9e7ffa1ac0f88a76182fe8795ba19b2056')}
for ident,(fn,sha) in cfg.items():
 if ident=='v60DeltPost':
  sm=json.loads((R/'v077-20261229-0530-restsafe-topology-manifest.json').read_text());parts=[]
  for p in sm['parts']:
   q=(R/p['name']).read_bytes();assert H(q)==p['sha256'];parts.append(q)
  npz=b''.join(parts);assert H(npz)==sm['sha256']
 else:
  npz=Z.read(ident+'-link.npz');p=next(x for x in M['npz']if x['name']==ident+'-link.npz');assert H(npz)==p['sha256']
 N=np.load(io.BytesIO(npz));a=(AT/fn).read_bytes();assert H(a)==sha
 dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);tr=np.frombuffer(a,dt,offset=84)['v'];U,C=np.unique(tr.reshape(-1,3),axis=0,return_counts=True)
 ids=N['rawIndices'];X=np.c_[-(U[:,0].astype(float)+14),1.70/.00555+U[:,2].astype(float)-1341,U[:,1].astype(float)+72+.08/.00555];assert np.array_equal(X[ids],N['positionsMm'])
 lookup={}
 for v in tr.reshape(-1,3):
  x,y,z=map(float,v);k=tuple(int(np.floor(q/.00555+.5))for q in [-(x+14)*.00555,1.70+(z-1341)*.00555,(y+72)*.00555+.08])
  if k not in lookup:lookup[k]=len(lookup)
 def key(v):
  x,y,z=map(float,v);return tuple(int(np.floor(q/.00555+.5))for q in [-(x+14)*.00555,1.70+(z-1341)*.00555,(y+72)*.00555+.08])
 mp=np.array([lookup[key(v)]for v in U[ids]],dtype='<u4');assert np.array_equal(mp,N['clusterIndices'])
 raw=(N['positionsMm']*.00555).astype('<f4').tobytes();faces=N['faces'].astype('<u4').tobytes();mapping=mp.tobytes();counts=C[ids].astype('<u4').tobytes()
 row={'id':ident,'sourceRawSha':sha,'rawRestSha':H(raw),'rawFacesSha':H(faces),'clusterMapSha':H(mapping),'countsSha':H(counts),'rawRestB64':base64.b64encode(raw).decode(),'facesB64':base64.b64encode(faces).decode(),'mappingB64':base64.b64encode(mapping).decode(),'countsB64':base64.b64encode(counts).decode(),'posCount':len(ids),'faceCount':len(N['faces'])};out.append(row)
Path('/tmp/raw-direct-0530.json').write_text(json.dumps({'scope':__doc__,'rows':out}))
print('Verified raw source subsets and cluster mapping',[(x['id'],x['posCount'],x['faceCount'])for x in out])
