"""Independent source-comparison, no new pins. DAS4 path endpoints registered
by similarity to current BodyParts3D neutral bone surfaces. This is a
cross-specimen numerical screening only; anatomical landmark adjudication
is required, and the source repository explicitly cautions against real
analysis using its converted model."""
import numpy as np,vtk,json,hashlib,itertools
from pathlib import Path as P
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial import cKDTree
W=P('recovery1229-0300');D=W/'das-reference';J=lambda p:json.loads(p.read_text());H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');S=P('recovery1228-2330/fresh-source');s=.00555
rng=np.random.default_rng(4300)
def poly(path):
 r=vtk.vtkXMLPolyDataReader() if path.suffix=='.vtp' else vtk.vtkSTLReader();r.SetFileName(str(path));r.Update()
 f=vtk.vtkTriangleFilter();f.SetInputConnection(r.GetOutputPort());f.Update();p=f.GetOutput()
 v=vtk_to_numpy(p.GetPoints().GetData()).astype(float);t=vtk_to_numpy(p.GetPolys().GetConnectivityArray()).reshape(-1,3).astype(int);return v,t
def sample(v,f,n):
 t=v[f];a=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1);p=rng.choice(len(f),size=n,p=a/a.sum());u=rng.random((n,2));u=np.where(u.sum(1)[:,None]>1,1-u,u);return t[p,0]+u[:,0,None]*(t[p,1]-t[p,0])+u[:,1,None]*(t[p,2]-t[p,0])
def fit(A,B):
 ma=A.mean(0);mb=B.mean(0);a=A-ma;b=B-mb;U,S,Vt=np.linalg.svd(a.T@b);C=np.eye(3);C[-1,-1]=np.linalg.det(U@Vt);R=U@C@Vt;scale=np.sum(S*np.diag(C))/np.sum(a*a);return scale,R,mb-scale*ma@R
def apply(x,q):return q[0]*x@q[1]+q[2]
def score(A,B,q,tree):
 Y=apply(A,q);d=tree.query(Y,workers=1)[0];e=cKDTree(Y).query(B,workers=1)[0];x=np.r_[d,e];return dict(rms=float(np.sqrt(np.mean(x*x))),median=float(np.median(x)),p95=float(np.percentile(x,95)),trimmed=float(np.sqrt(np.mean(np.sort(x)[:int(.9*len(x))]**2))))
def refine(A,B,q,steps):
 tree=cKDTree(B)
 for _ in range(steps):
  Y=apply(A,q);d,j=tree.query(Y,workers=1);e,i=cKDTree(Y).query(B,workers=1)
  ok=d<=np.quantile(d,.9);ok2=e<=np.quantile(e,.9)
  q1=fit(np.r_[A[ok],A[i[ok2]]],np.r_[B[j[ok]],B[ok2]])
  if np.linalg.norm(q1[2]-q[2])<1e-5 and np.linalg.norm(q1[1]-q[1])<1e-6:q=q1;break
  q=q1
 return q,score(A,B,q,tree)
# Use independently calculated PCA frames and all proper orientation hypotheses.
results={};templates={}
for k,n,f in [('clavicle','rclavicle.vtp','FMA13322.stl'),('scapula','rscapula.vtp','FMA13395.stl'),('humerus','rhumerus.vtp','FMA23130.stl')]:
 v,F=poly(D/n);v*=1000;x,T=poly(AT/f);x=np.c_[-(x[:,0]+14),1.70/s+x[:,2]-1341,x[:,1]+72+.08/s]
 A=sample(v,F,5000);B=sample(x,T,9000);Ac=A-A.mean(0);Bc=B-B.mean(0)
 _,a=np.linalg.eigh(Ac.T@Ac);_,b=np.linalg.eigh(Bc.T@Bc);a=a[:,::-1];b=b[:,::-1]
 scale=np.sqrt(np.sum(Bc*Bc)/len(B)/ (np.sum(Ac*Ac)/len(A)))
 coarse=[]
 for p in itertools.permutations(range(3)):
  for signs in itertools.product([-1,1],repeat=3):
   R=a@np.eye(3)[:,p]@np.diag(signs)@b.T
   if np.linalg.det(R)<.99:continue
   q=(scale,R,B.mean(0)-scale*A.mean(0)@R);q,r=refine(A,B,q,18);coarse.append((q,r))
 coarse.sort(key=lambda t:t[1]['trimmed'])
 full=[]
 for q,_ in coarse[:5]:
  q,r=refine(A,B,q,70);full.append((q,r))
 full.sort(key=lambda t:t[1]['trimmed']);q,r=full[0]
 # Independent sample for reporting, avoids fit-set RMS gaming.
 Av=sample(v,F,11000);Bv=sample(x,T,18000);validation=score(Av,Bv,q,cKDTree(Bv))
 results[k]={'sourceGeometry':n,'sourceSHA':H(D/n),'targetGeometry':f,'targetSHA':H(AT/f),'scale':float(q[0]),'rotationRowConvention':q[1].tolist(),'translationMm':q[2].tolist(),'training':r,'validation':validation,'nextHypotheses':[{'scale':float(z[0]),'rms':m['rms'],'trimmed':m['trimmed'],'rotationDifferenceDegrees':float(np.degrees(np.arccos(np.clip((np.trace(z[1]@q[1].T)-1)/2,-1,1))))}for z,m in full[1:]]}
 templates[k]=(q,v,F,x,T);print(k,results[k],flush=True)
# Apply only to model path endpoints, not a full attachment footprint.
source={r['id']:r for r in J(S/'receipt.json')['source']}
def get(id,key,dt):
 p=source[id]['files'][key];b=(S/p['name']).read_bytes();assert hashlib.sha256(b).hexdigest()==p['sha'];return np.frombuffer(b,dt)
points=[]
for name in J(D/'paths.json')['paths']:
 if not name['name'].startswith('delt'):continue
 for i,p in [(0,name['points'][0]),(-1,name['points'][-1])]:
  k=p['frame'].split('/')[-1].replace('_r','')
  if k not in templates:continue
  q,v,F,x,T=templates[k];loc=np.array(p['loc'])*1000;z=apply(loc,q)
  rec={'bundle':name['name'],'endpoint':'origin' if i==0 else 'insertion','bone':k,'referenceMm':loc.tolist(),'mappedMm':z.tolist(),'nearestReferenceMeshVertexMm':float(cKDTree(v).query(loc)[0]),'nearestTargetBoneVertexMm':float(cKDTree(x).query(z)[0]),'muscles':{}}
  for mid in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
   X=get(mid,'rest','<f4').reshape(-1,3).astype(float)/s;w=get(mid,'weights','<f4');fixed=(w==0) if i==0 else (w==1);rec['muscles'][mid]={'minMeshVertexMm':float(cKDTree(X).query(z)[0]),'minFixedVertexMm':None if not fixed.any() else float(cKDTree(X[fixed]).query(z)[0]),'fixedCount':int(fixed.sum())}
  points.append(rec)
out={'scope':__doc__,'reference':J(D/'paths.json')|{'paths':None},'bones':results,'mappedEndpoints':points,'anatomicalRegistrationCertified':False,'sourceFixedPinsChanged':0,'releaseReady':False}
(W/'das-source-comparison.json').write_text(json.dumps(out,indent=2));print('COMPLETE',len(points),flush=True)
