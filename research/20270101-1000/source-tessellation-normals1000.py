"""Compare area-weighted native normals with angle-weighted normals as a
source-conforming tessellation-invariant shading diagnostic. No vertex, owner,
contact or geometry changes. Unused vertices explicitly excluded."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path('../grid1000/sparse-payload');R=Path('research/20270101-1000')
m=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest()
K=np.fromfile(P/'retained.u32','<u4');assert H(K.tobytes())==m['retainedFullVertexSHA']
def case(r):
 h,l,f=[(P/r[k]).read_bytes()for k in ('hi','lo','f')]
 assert all(H(a)==r[k]for a,k in zip((h,l,f),('highSHA','lowSHA','facesSHA')))
 V=(np.frombuffer(h,'<f4').astype('f8')+np.frombuffer(l,'<f4').astype('f8')).reshape(-1,3);F=np.frombuffer(f,'<u4').reshape(-1,3)
 assert H(V.tobytes())==r['decodedSHA']
 T=V[F];E=np.roll(T,-1,axis=1)-T;C=np.cross(E[:,0],-E[:,2]);area=np.linalg.norm(C,axis=1);assert np.all(area>0);N=C/area[:,None]
 # Each true surface corner's interior angle is atan2(|edge cross|, dot), stable for slivers.
 A=np.stack([np.arctan2(area,np.einsum('ij,ij->i',E[:,i],-E[:,(i-1)%3]))for i in range(3)],axis=1)
 normal={}
 for kind,W in [('angle',A),('area',np.broadcast_to(area[:,None],A.shape))]:
  v=np.zeros_like(V);np.add.at(v,F.ravel(),(W[:,:,None]*N[:,None,:]).reshape(-1,3));norm=np.linalg.norm(v,axis=1);used=np.bincount(F.ravel(),minlength=len(V))>0;assert np.all(norm[used]>0)
  q=v/np.where(norm==0,1,norm)[:,None];normal[kind]=q
  q.astype('<f4').tofile(P/(r['mode']+'-'+kind+'-normal.bin'))
 return normal,used
A,a=case(m['rows'][0]);B,b=case(m['rows'][1]);use=a[K]&b
def diff(u,v):
 d=np.einsum('ij,ij->i',u,v);c=np.linalg.norm(np.cross(u,v),axis=1);t=np.degrees(np.arctan2(c,d))
 return {'count':len(t),'quantilesDegrees':dict(zip(['min','p50','p90','p95','p99','p999','max'],np.quantile(t,[0,.5,.9,.95,.99,.999,1]).tolist())),'overDegrees':{str(x):int((t>x).sum())for x in [.01,.1,1,5,10,20,30]}}
s={'scope':__doc__,'fullUsed':int(a.sum()),'sparseUsed':int(b.sum()),'sharedUsed':int(use.sum()),'retainedButUnused':int(len(K)-sum(use)),'areaFullSparse':diff(A['area'][K][use],B['area'][use]),'angleFullSparse':diff(A['angle'][K][use],B['angle'][use]),'fullAngleVersusNativeArea':diff(A['angle'][a],A['area'][a]),'sparseAngleVersusNativeArea':diff(B['angle'][b],B['area'][b]),'releaseReady':False}
s['files']={p.name:H(p.read_bytes())for p in P.glob('*-angle-normal.bin')}
(R/'source-tessellation-normals1000.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))
