"""Separate source-connected chart DQS surface baseline, same displayed muscle.
All 70 coincident links enforced exactly, source faces/vertices unmodified,
same fixed/slide owner sets. This dual-quaternion harmonic surface predictor is NOT a volume,
contact, tissue, rendering, clinical or release qualification. Unowned tiny
components are left unchanged only as a diagnostic."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
from scipy.sparse import coo_matrix,csgraph
from scipy.sparse.linalg import spsolve
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');X=X0.astype(float)/S;F=rd('faces').astype(int);ids=rd('sourceIndex')[rd('pins')];owners=rd('owners')
labels=np.load('research/20261229-2330/native-lat-source2330.npz');assert np.array_equal(labels['F'],F);labels=labels['labels']
# Equal coordinates share a solver node only; original vertices and connectivity
# remain distinct. Do not infer a material seam from proximity.
U,inv=np.unique(X0,axis=0,return_inverse=True);U=U.astype(float)/S;E=np.unique(np.sort(inv[F[:,[[0,1],[1,2],[2,0]]]].reshape(-1,2),axis=1),axis=0);E=E[E[:,0]!=E[:,1]]
dist=np.linalg.norm(U[E[:,0]]-U[E[:,1]],axis=1);assert np.all(dist>0)
# Diagnostic inverse edge-length conductance; no material constitutive law.
w=1/np.maximum(dist,1e-8);A=coo_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(U),len(U))).tocsr();L=csgraph.laplacian(A).tocsr();nc,comp=csgraph.connected_components(A,directed=False)
rfile=Path('research/20261231-0330/stock-broad-receipt0330.json.gz');r=json.load(gzip.open(rfile));assert r['allPassed']
N=lambda v:np.linalg.norm(v,axis=-1)
src=X[F];sa=N(np.cross(src[:,1]-src[:,0],src[:,2]-src[:,0]));E0=N(src-src[:,[1,2,0]]);assert np.all(sa>0) and np.all(E0>0)
def mul(a,b):
 av=a[...,:3];bv=b[...,:3];aw=a[...,3:4];bw=b[...,3:4]
 return np.concatenate([aw*bv+bw*av+np.cross(av,bv),aw*bw-np.sum(av*bv,axis=-1,keepdims=True)],axis=-1)
def conj(a):return np.concatenate([-a[...,:3],a[...,3:4]],axis=-1)
def dqs(U,W,bones):
 qr=[np.array([0.,0.,0.,1.])];qd=[np.zeros(4)]
 for k in ['scapula','humerus']:
  b=bones[k];q=np.asarray(b['q']);q=q if q[3]>=0 else -q
  t=np.array(b['p'])/S-Rotation.from_quat(q).apply(np.array(b['rest'])/S)
  qr.append(q);qd.append(.5*mul(np.r_[t,0.],q))
 A=W@np.asarray(qr);B=W@np.asarray(qd);n=np.linalg.norm(A,axis=1,keepdims=True);assert np.all(n>1e-8)
 A=A/n;B=B/n;B=B-np.sum(A*B,axis=1,keepdims=True)*A
 t=2*mul(B,conj(A))[:,:3];u=A[:,:3];z=2*np.cross(u,U);return U+A[:,3:4]*z+np.cross(u,z)+t
rows=[];coverage=[]
for m in ['fixed','slide']:
 sel=owners!=1 if m=='slide' else np.ones(len(ids),bool);pin=inv[ids[sel]];o=owners[sel];assert len(np.unique(pin))==len(pin)
 W=np.zeros((len(U),3));W[pin,o]=1;frozen=[]
 for c in range(nc):
  ii=np.flatnonzero(comp==c);pp=ii[np.isin(ii,pin)];free=ii[~np.isin(ii,pin)]
  if not len(pp):W[ii,0]=1;frozen.append(int(len(ii)));continue
  if len(free):W[free]=spsolve(L[free][:,free],-L[free][:,pp]@W[pp])
 assert W.min()>-1e-7 and W.max()<1+1e-7 and np.max(abs(W.sum(1)-1))<1e-7 and np.array_equal(W[pin,o],np.ones(len(pin)))
 coverage.append({'mode':m,'solverNodes':len(U),'sourceVertices':len(X),'seamCollapsedSolverOnly':len(X)-len(U),'unownedComponentSizes':frozen,'ownerCount':len(pin),'weightSHA':H(W.tobytes())})
 for p in r['poses']:
  a=p['angle'];bones=p['meta']['bones'];Z=dqs(U,W,bones)
  V=Z[inv];pos=(V*S).astype('<f4');expected=X0[ids[sel]].copy()
  for g,k in [(1,'scapula'),(2,'humerus')]:
   sl=o==g;b=bones[k];expected[sl]=(Rotation.from_quat(b['q']).apply(X[ids[sel][sl]]-np.array(b['rest'])/S)*S+np.array(b['p'])).astype('<f4')
  assert np.array_equal(pos[ids[sel]],expected)
  # Metrics on actual F32 display positions. No surface self/neighbor/bone or volume claim.
  Y=pos.astype(float)/S;T=Y[F];er=N(T-T[:,[1,2,0]])/E0;ar=N(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]))/sa;edge=(er<.5)|(er>2);area=(ar<.5)|(ar>2)
  per=[]
  for c in np.unique(labels):
   s=(labels[F[:,0]]==c);per.append({'component':int(c),'faces':int(s.sum()),'edgeRatioFail':int(edge[s].sum()),'areaRatioFail':int(area[s].sum()),'minEdgeRatio':float(er[s].min()),'maxEdgeRatio':float(er[s].max()),'minAreaRatio':float(ar[s].min()),'maxAreaRatio':float(ar[s].max())})
  row={'mode':m,'angle':a,'ownerCount':len(pin),'exactOwnerHigh':True,'allExactCoincidentSeamsSameCoordinate':True,'edgeRatioFail':int(edge.sum()),'areaRatioFail':int(area.sum()),'positionSHA':H(pos.tobytes()),'componentMetrics':per,'releaseReady':False};rows.append(row);print(m,a,row['edgeRatioFail'],row['areaRatioFail'],flush=True)
q={'scope':__doc__,'sourceSHA':M['files']['sourceFloat32']['sha256'],'facesSHA':M['files']['faces']['sha256'],'rigReceiptSHA':H(rfile.read_bytes()),'coverage':coverage,'rows':rows,'releaseReady':False};Path('research/20261231-0930/component-dqs-diagnostic0930.json').write_text(json.dumps(q,indent=2))
