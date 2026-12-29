"""Additional material-direction diagnostic. Three original edge ratios and
triangle area ratio may all satisfy the previous surface checks while
the intrinsic affine triangle map has a stretched/compressed direction.
No clinical threshold or existing release criteria are silently changed."""
import numpy as np,json,hashlib
from pathlib import Path
D=Path('../../work0800/results');O=Path('../../work0830/results');R=Path('research');P=Path('/tmp/native-lat-field0200');S=.00555;N=lambda q:np.linalg.norm(q,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];orig=np.r_[L,B];F0=np.r_[F,G+len(L)];labels=np.r_[lab,np.full(len(B),10)];rest=np.r_[X,Y]
p=np.load(D/'localarap-risk-revert-40800.npz');base=orig.copy();base[p['index']]=p['position'];p=O/'ambient-repair-6-0.2-strict0830.npz';assert H(p.read_bytes())=='7b64b5600060c6666b9246c5633290b8ea71b1e9e96f9e359d7eca770e321672';q=np.load(p);try0=orig.copy();try0[q['index']]=q['position']
x=rest[F0];a=x[:,1]-x[:,0];b=x[:,2]-x[:,0];la=N(a);unit=a/np.maximum(la[:,None],1e-30);along=np.einsum('ij,ij->i',b,unit);height=N(np.cross(a,b))/np.maximum(la,1e-30);valid=(la>1e-8)&(height>1e-8)
def singular(v):
 z=v.astype(float)[F0]/S;a=z[:,1]-z[:,0];b=z[:,2]-z[:,0];u=a/np.maximum(la[:,None],1e-30);w=(b-u*along[:,None])/np.maximum(height[:,None],1e-30);J=np.stack([u,w],axis=2);s=np.linalg.svd(J,compute_uv=False);return s
s0=singular(base);s1=singular(try0);valid0=valid&np.isfinite(s0).all(1)&np.isfinite(s1).all(1);bad=lambda s:((s[:,0]>2)|(s[:,1]<.5))&valid0
b0=bad(s0);b1=bad(s1);rr=[]
for k in np.unique(labels):
 mask=(labels[F0]==k).all(1);v=mask&valid0;r={'part':int(k),'faces':int(mask.sum()),'valid':int(v.sum()),'priorDirectionalOutside':int((b0&v).sum()),'candidateDirectionalOutside':int((b1&v).sum()),'newOutside':int((b1&~b0&v).sum()),'removedOutside':int((b0&~b1&v).sum()),'priorMaxStretch':float(s0[v,0].max()),'priorMinStretch':float(s0[v,1].min()),'candidateMaxStretch':float(s1[v,0].max()),'candidateMinStretch':float(s1[v,1].min())};rr.append(r)
out={'scope':__doc__,'rows':rr,'totalFaces':len(F0),'validFaces':int(valid0.sum()),'priorDirectionalOutside':int(b0.sum()),'candidateDirectionalOutside':int(b1.sum()),'newOutside':int((b1&~b0).sum()),'removedOutside':int((b0&~b1).sum()),'releaseReady':False}
(O/'ambient-directional-shape0830.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items()if k!='rows'}))
