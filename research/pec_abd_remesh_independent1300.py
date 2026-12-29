"""Independent exact boundary and positive material check for the stored abdomen remesh.
Compare four alternative numerical material discretizations; no shape or release change.
"""
from pathlib import Path as P
import numpy as np,json,hashlib
from determinant_guard0930 import determinant_coefficients,positive_segment
H=lambda b:hashlib.sha256(b).hexdigest()
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
A=folder('pecraw1130');early=folder('early1200');old=np.load(A/'v60PecAbd'/'source-raw-and-lift.npz');V=old['positionsMm'];F=old['faces'].astype(int)
O=P('test-results/v077-abd-remesh-independent1300');O.mkdir(parents=True,exist_ok=True)
def key(a):return a[np.lexsort(a.T[::-1])]
def det(W,E):
 d=W[E[:,1:]]-W[E[:,0,None]];return np.einsum('ij,ij->i',d[:,0],np.cross(d[:,1],d[:,2]))
result=[]
for folderName,kind in [('seed1300','quality'),('qual1300','q12'),('qual1300','q11'),('qual1300','q14d10')]:
 D=folder(folderName)/kind;r=D/'rest.npz';q=np.load(r);W=q['nodesMm'];E=q['elements'];I=q['boundaryIndices'];assert np.array_equal(W[I],V)
 faces=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(faces,axis=0,return_counts=True);assert c.max()==2
 boundary=u[c==1];assert np.array_equal(key(boundary),key(np.sort(I[F],axis=1)))
 de=det(W,E);assert (de>0).all()
 restVolume=float(de.sum()/6);S=V-V.mean(0);surfaceVolume=float(np.einsum('ij,ij->i',S[F[:,0]],np.cross(S[F[:,1]],S[F[:,2]])).sum()/6);assert abs(restVolume-abs(surfaceVolume))<1e-6
 base=np.stack([W[E[:,j]]-W[E[:,0]]for j in (1,2,3)],axis=2);inv=np.linalg.inv(base)
 row={'kind':kind,'restSHA':H(r.read_bytes()),'sourceBoundaryAndFaceExact':True,'elements':len(E),'interior':len(W)-len(I),'restVolume':restVolume,'surfaceVolume':surfaceVolume,'poses':[]}
 for a in [.02,.12]:
  f=D/f'pose-a{a:g}.npz';P1=np.load(f)['nodesMm'];q0=np.load(early/f'diagnostic-a{a:g}.npz');off=q0['offset'];assert np.array_equal(P1[I],q0['coordinatesMm'][off[1]:off[2]])
  dj=det(P1,E)/de;D1=np.stack([P1[E[:,j]]-P1[E[:,0]]for j in (1,2,3)],axis=2)@inv;assert np.max(abs(dj-np.linalg.det(D1)))<1e-8
  d0=np.broadcast_to(np.eye(3),D1.shape);cert=positive_segment(determinant_coefficients(d0,D1-d0),1.)
  bad=(dj<.5)|(dj>2);neg=dj<=0;res={'a':a,'poseSHA':H(f.read_bytes()),'storedBoundaryExact':True,'nonpositive':int(neg.sum()),'bandOut':int(bad.sum()),'minJ':float(dj.min()),'maxJ':float(dj.max()),'positiveStraightDiagnostic':bool(cert),'negativeRestVolumeMm3':float(de[neg].sum()/6)}
  row['poses'].append(res)
 result.append(row);print('INDEPENDENT_MATERIAL',json.dumps(row),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':result,'releaseReady':False},indent=2))
