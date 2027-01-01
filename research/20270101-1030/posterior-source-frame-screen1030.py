"""Source-relative proximal posterior-deltoid diagnostic on unchanged native stock mesh.
No new owner: original weight 0/1 positions are byte-identical. Weight taper
moves only free tissue toward its *existing* scapular frame, not toward
a fabricated attachment or a coverage target. Coarse native material view
only; exact raw anatomical source preserved separately. Research only."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
P=Path('/tmp/stock-midpoint0030');C=Path('../grid1030');R=Path('research/20270101-1030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(P/'receipt.json'));ref=json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));assert sr==ref and sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];k='v60DeltPost';r=next(x for x in sr['source']if x['id']==k)
def read(q,p,t,d=3):
 b=(p/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,d)
X=read(r['files']['rest'],P/'reference','<f4').astype('f8')/S;F=read(r['files']['faces'],P/'reference','<u4');V=read(pose['files'][k],P,'<f4').astype('f8')/S;w=read(r['files']['weights'],P/'reference','<f4',1).ravel()
rg=rig['scapula'];sc=Rotation.from_quat(rg['q']).apply(X-np.array(rg['rest'])/S)+np.array(rg['p'])/S;delta=sc-V
fixed=(w==0)|(w==1);delta[fixed]=0;assert fixed.any()
q=json.load(gzip.open(R/'deltoid-rim-witness1030.json.gz'));g=[x for x in q if x['muscle']==k and x['bone']=='scapula'and abs(x['sourceSignedMm'])<=1 and x['actualSignedMm']>2 and x['actualSignedMm']-x['sourceSignedMm']>1 and not x['uncertain']];assert len(g)==161
src=np.array([x['sourceMm']for x in g]);ss=np.array([x['stockFace']for x in g]);bary=np.array([x['bary']for x in g]);base=np.einsum('ij,ijk->ik',bary,V[F[ss]]);rigid=np.einsum('ij,ijk->ik',bary,sc[F[ss]]);dist=cKDTree(src).query(X)[0]
def smoothstep(t):t=np.clip(t,0,1);return t*t*(3-2*t)
N=lambda x:np.linalg.norm(x,axis=-1)
def shape(Y):
 A=Y[F];return N(A-A[:,[1,2,0]]),N(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]))
e0,a0=shape(X);e1,a1=shape(V);assert (e0>0).all()and(a0>0).all()
er=e1/e0;ar=a1/a0
bad0=((er<.5)|(er>2)).any(1)|(ar<.5)|(ar>2)
def loss(x):return np.maximum(.5-x,0)+np.maximum(x-2,0)
result=[];C0=C/'posterior-source-frame';C0.mkdir(exist_ok=True)
for taper in [.12,.20,.30]:
 for radius in [0.,8.,16.]:
  # A source-space window is optional, never selected by moving source pins.
  mask=1. if radius==0 else 1-smoothstep((dist-radius*.35)/(radius*.65))
  beta=(1-smoothstep(w/taper))*mask;beta[fixed]=0
  for gain in [.25,.5,.75,1.]:
   Z=V+gain*beta[:,None]*delta;assert np.array_equal(Z[fixed],V[fixed])
   e,a=shape(Z);re=e/e0;ra=a/a0;bad=((re<.5)|(re>2)).any(1)|(ra<.5)|(ra>2);worse=((loss(re)>loss(er)+1e-6).any(1)&bad0)|((loss(ra)>loss(ar)+1e-6)&bad0)
   moved=np.linalg.norm(Z-V,axis=1);p=np.einsum('ij,ijk->ik',bary,Z[F[ss]])
   progress=N(base-rigid)-N(p-rigid)
   tag=f't{taper:g}-r{radius:g}-g{gain:g}';s=dict(tag=tag,taper=taper,radius=radius,gain=gain,changedVertices=int((moved>1e-10).sum()),maxShiftMm=float(moved.max()),meanSelectedTowardExistingScapulaMm=float(progress.mean()),selectedImproved=int((progress>1e-6).sum()),shapeBad=int(bad.sum()),newBadFaces=int((bad&~bad0).sum()),oldBadWorsened=int(worse.sum()),oldBadRemoved=int((bad0&~bad).sum()))
   result.append(s)
   # Save a small screened diagnostic set, not production or accepted candidates.
   if gain in [.25,.5,1.]and radius in [0.,16.]and taper in [.12,.2,.3]:
    Z.astype('<f8').tofile(C0/(tag+'.mm.f64'))
out=dict(scope=__doc__,baselineBad=int(bad0.sum()),sourceGuideCount=len(g),sourceFixedOriginalCoarseVertices=int(fixed.sum()),sourceWeight0=int((w==0).sum()),sourceWeight1=int((w==1).sum()),selectedRigidTransportDifferenceQuantilesMm=np.quantile(N(base-rigid),[0,.25,.5,.75,1]).tolist(),rows=result,releaseReady=False)
(R/'posterior-source-frame-screen1030.json').write_text(json.dumps(out,indent=2));print('baseline',out['baselineBad'],'selected rigid delta',out['selectedRigidTransportDifferenceQuantilesMm']);print(sorted(result,key=lambda x:(x['newBadFaces']+x['oldBadWorsened'],-x['meanSelectedTowardExistingScapulaMm']))[:8])
