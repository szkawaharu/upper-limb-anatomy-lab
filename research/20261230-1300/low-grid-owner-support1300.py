"""Audit exact low-angle owner/support node grouping for the unchanged
phase lattice. Geometry-only preparation, no angle acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,itertools
from scipy.spatial.transform import Rotation
D=Path('../../work1300/results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'));S=.00555
def rd(k):
 r=m['files'][k];b=(P/r['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces');pins=rd('sourceIndex')[rd('pins')];owner=rd('owners');dist=np.load('../../work1100/results/neutral-humerus-distance-fixed1100.npz')['sourceSigned'];rig=json.load(open('../../work1100/results/rig-low-full1100.json'))
rows=[]
for mode in ['fixed','slide']:
 g=np.load(f'../../work1230/results/constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz');pr=json.load(open(f'../../work1230/results/constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.json'));W=g['mapped'];lo=g['origin'];h=float(g['step']);n=g['sourceShape'];N=int(np.prod(n))
 coords=np.stack(np.unravel_index(np.arange(N),tuple(n)),1);node=lo+coords*h;flat=W.reshape(-1,3);t=(X-lo)/h;i=np.floor(t).astype(int);ok=((i>=0)&(i<n-1)).all(1);u=t-i;o=np.argsort(-u,axis=1);uu=np.take_along_axis(u,o,1);w=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];a=i.copy();b=i.copy();b[np.arange(len(i)),o[:,0]]+=1;c=b.copy();c[np.arange(len(i)),o[:,1]]+=1;I=np.zeros((len(i),4),int)
 for k,e in enumerate([a,b,c,i+1]):I[ok,k]=np.ravel_multi_index(e[ok].T,tuple(n))
 def cubes(faces):
  ids=[]
  for fid in faces:
   pts=X[F[fid]];low=np.floor((pts.min(0)-lo)/h).astype(int);high=np.floor((pts.max(0)-lo)/h).astype(int);assert (low>=0).all()and(high<n-1).all()
   for j in itertools.product(*(range(low[k],high[k]+2)for k in range(3))):ids.append(np.ravel_multi_index(j,tuple(n)))
  return np.unique(ids).astype(int)
 hum=pins[owner==2];core=np.unique(np.r_[hum,np.flatnonzero(dist<=1.5)]);assert ok[core].all()
 H=np.unique(np.r_[I[core].ravel(),cubes(pr['geometricWitnessFaces'])]);trunk=pins[owner==0];scap=pins[owner==1];T=np.unique(np.r_[I[trunk[ok[trunk]]].ravel(),cubes(pr['geometricStationaryWitnessFaces'])]);A=np.unique(I[scap[ok[scap]]].ravel()) if mode=='fixed'else np.empty(0,int);boundary=np.flatnonzero(((coords==0)|(coords==n-1)).any(1));L=np.unique(np.r_[H,T,A,boundary])
 groups={'humerus':H,'scapula':A,'trunk+geometric':T,'boundary':boundary};pairs={}
 for a,b in itertools.combinations(groups,2):pairs[a+'/'+b]=int(np.intersect1d(groups[a],groups[b]).size)
 def transform(r,z):return Rotation.from_quat(r['q']).apply(z-np.array(r['rest'])/S)+np.array(r['p'])/S
 neutralH=transform(rig['0']['humerus'],node[H]);neutralA=transform(rig['0']['scapula'],node[A]);zeroErr=max(np.max(abs(flat[H]-neutralH),initial=0),np.max(abs(flat[A]-neutralA),initial=0),np.max(abs(flat[T]-node[T]),initial=0),np.max(abs(flat[boundary]-node[boundary]),initial=0))
 row={'mode':mode,'gridShape':n.tolist(),'totalNodes':N,'activeSourceVertices':int(ok.sum()),'trueHumeralOwnersOutside':int((~ok[hum]).sum()),'trueScapularOwnersOutside':int((~ok[scap]).sum()),'trueTrunkOwnersOutside':int((~ok[trunk]).sum()),'HumeralNodes':len(H),'ScapularNodes':len(A),'StaticNodes':len(T),'BoundaryNodes':len(boundary),'pairOverlaps':pairs,'neutralMaximumConstraintDifferenceMm':float(zeroErr),'originalGridSHA':hashlib.sha256(W.tobytes()).hexdigest(),'releaseReady':False};rows.append(row);print(row,flush=True)
 np.savez_compressed(D/f'low-grid-owner-{mode}1300.npz',origin=lo,step=h,sourceShape=n,humerus=H,scapula=A,stationary=T,boundary=boundary,locked=L)
(D/'low-grid-owner-support1300.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2))
