"""Fixed-mask feasibility of exact GPU body contacts for source minor 0deg.
Source proxies fixed across trials; all-pinned SAT pair cannot be corrected by moving free minor vertices alone."""
import numpy as np,json,gzip,hashlib,zipfile,io,vtk
from pathlib import Path as P
R=P('research');O=P('test-results/stock-contact-fixed-mask-0800');O.mkdir(parents=True,exist_ok=True);s=.00555
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
meta=json.loads((R/'v077-20261229-0730-exact-source-field-tetra-manifest.json').read_text())
parts=[]
for k in meta['parts']:
 b=(R/k['name']).read_bytes();assert H(b)==k['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==meta['sha256']
with zipfile.ZipFile(io.BytesIO(b)) as z:
 q=np.load(io.BytesIO(z.read('teresMinor-bindings.npz')));origin=q['origin'];ins=q['insertion'];pin=origin|ins
M=json.load(open(R/'cuff-0730/manifest.json'))
def cdata(n):
 m=M[n];b=gzip.decompress((R/'cuff-0730'/m['file']).read_bytes());assert H(b)==m['sha256'];return b
F=np.frombuffer(cdata('teresMinor-faces.u32'),'<u4').reshape(-1,3).astype(int)
Y=np.frombuffer(cdata('0-teresMinor-harmonic-dqs.f32'),'<f4').reshape(-1,3).astype(float)/s
C=np.fromfile(R/'v077-20261229-0730-minor-neo-dual-0.f32','<f4').reshape(-1,3).astype(float)/s
assert len(F)==15224 and pin.sum()==1792 and np.array_equal(C[pin],Y[pin])
def file(d,x):
 p=d/x['file'];b=p.read_bytes();assert H(b)==x['sha'];return b
A=P('/tmp/body0800/procedural');S=P('/tmp/body0800/p53')
# locate extraction roots for prior exact artifacts.
A=next(p.parent for p in A.rglob('receipt.json'));S=next(p.parent for p in S.rglob('receipt.json'))
r=json.load(open(A/'receipt.json'));q=json.load(open(S/'receipt.json'));fr=next(x for x in r['frames']if x['elev']==0);qa=next(x for x in q['source']if x['elev']==0);assert fr['meta']['bones']==qa['meta']['bones'] and fr['meta']['fullPose']==qa['meta']['fullPose']
B={}
for x in fr['rows']:
 n=x['name']
 if n in ['teresMinor','tendonTeresMinor']:continue
 f=(A/f'0-{n}-faces.u32').read_bytes();v=(A/f'0-{n}-positions.f32').read_bytes();assert H(f)==x['facesSHA'] and H(v)==x['positionsSHA'] and x['uploadExact']
 B[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int),None)
for x in qa['rows']:
 n=x['id'];v=file(S,x['positions']);f=file(S,x['faces']);w=file(S,x['weights']);w=np.frombuffer(w,'<f4');B[n]=(np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(f,'<u4').reshape(-1,3).astype(int),(w==0)|(w==1))
for n in ['supraspinatus','infraspinatus','teresMajor']:
 v=np.frombuffer(cdata(f'0-{n}-harmonic-dqs.f32'),'<f4').reshape(-1,3).astype(float)/s;f=np.frombuffer(cdata(f'{n}-faces.u32'),'<u4').reshape(-1,3).astype(int)
 with zipfile.ZipFile(io.BytesIO(b))as z:
  u=np.load(io.BytesIO(z.read(n+'-bindings.npz')));m=u['origin']|u['insertion']
 B['source-'+n]=(v,f,m)
def pair(X,V,G):
 if not (((X.min(0)<=V.max(0))&(V.min(0)<=X.max(0))).all()):return set(),set(),0
 return enumerate_pairs(X[F],V[G])
def counts(pairs,G,neighborPin,X):
 ij=np.asarray(sorted(pairs),int).reshape(-1,2)
 if not len(ij):return {'pairs':0,'targetFixedVertexCount':[0]*4,'fullyFixedTargetFaces':[],'fullyFixedBoth':None}
 a=ij[:,0];v=F[a];n=pin[v].sum(1);area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2
 r={'pairs':len(ij),'targetFixedVertexCount':np.bincount(n,minlength=4).tolist(),'fullyFixedTargetFaces':np.unique(a[n==3]).tolist(),'fullyFixedTargetPairs':ij[n==3].tolist(),'targetFaces':np.unique(a).size,'targetFaceArea':float(area[np.unique(a)].sum()),'pinnedOriginAll':int(origin[v].all(1).sum()),'pinnedInsertionAll':int(ins[v].all(1).sum())}
 if neighborPin is not None:r['fullyFixedBoth']=int(((n==3)&neighborPin[G[ij[:,1]]].all(1)).sum())
 else:r['fullyFixedBoth']=None
 return r
rows=[]
for n,(v,g,w) in B.items():
 p0,u0,_=pair(Y,v,g);p1,u1,_=pair(C,v,g)
 if p0 or p1 or u0 or u1:
  row={'neighbor':n,'DQS':counts(p0,g,w,Y),'dual':counts(p1,g,w,C),'new':counts(p1-p0,g,w,C),'unresolved':[len(u0),len(u1)]}
  rows.append(row);print(json.dumps(row),flush=True)
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
assert len(B)==110 # 92 -2 +17 +3
