"""First low-angle common-map research continuation from numerically
verified neutral lattice. Exact bone owner affine groups at the sampled
rig, harmonic extension of small incremental node displacement, same
source partition. Does not claim physical or all-direction acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=Path('../../work2030advance');OLD=Path('../../work1300/results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'));S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];angle=float(sys.argv[2]);mu=float(sys.argv[3]);rig=json.load(open('../../work2030advance/rig-merged2030.json'));assert f'{angle:.9g}'in rig
def rd(k):
 r=m['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');X=X0.astype(float)/S;pins=rd('sourceIndex')[rd('pins')];owners=rd('owners')
g=np.load(f'../../work1230/results/constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz');support=np.load(OLD/f'low-grid-owner-{mode}1300.npz');W0=g['mapped'];lo=g['origin'];n=g['sourceShape'];h=float(g['step']);N=int(np.prod(n));coords=np.stack(np.unravel_index(np.arange(N),tuple(n)),1);node=lo+coords*h;flat=W0.reshape(-1,3)
Hidx=support['humerus'];Aidx=support['scapula'];T=support['stationary'];B=support['boundary'];locked=support['locked'];free=np.setdiff1d(np.arange(N),locked)
def transform(r,z):return Rotation.from_quat(r['q']).apply(z-np.array(r['rest'])/S)+np.array(r['p'])/S
r=rig[f'{angle:.9g}'];dv=np.zeros_like(node);targetH=transform(r['humerus'],node[Hidx]);targetA=transform(r['scapula'],node[Aidx]);dv[Hidx]=targetH-flat[Hidx];dv[Aidx]=targetA-flat[Aidx]
# Static geometric serratus witness support is provisional at nonzero
# angle. Other stock muscles use actual pose; independently re-audit.
stride=np.array([n[1]*n[2],n[2],1]);E=[]
for k in range(3):
 i=np.flatnonzero(coords[:,k]<n[k]-1);E.append(np.c_[i,i+stride[k]])
E=np.concatenate(E);L=coo_matrix((np.tile([1.,-1.],len(E)),(np.repeat(np.arange(len(E)),2),E.ravel())),shape=(len(E),N)).tocsr();K=L.T@L
A=K[free][:,free]+diags(np.full(len(free),mu));rhs=-K[free][:,locked]@dv[locked]
fac=splu(A.tocsc());dv[free]=fac.solve(rhs)
Z=flat+dv;Z[Hidx]=targetH;Z[Aidx]=targetA;Z[T]=node[T];Z[B]=node[B];W=Z.reshape(W0.shape)
# Exact old source grid, map original vertices using the same affine
# sampled field; owner check separately against actual rigid transforms.
def apply(X):
 t=(X-lo)/h;i=np.floor(t).astype(int);ok=((i>=0)&(i<n-1)).all(1);j=i[ok];u=t[ok]-j;o=np.argsort(-u,axis=1);v=np.take_along_axis(u,o,1);w=np.c_[1-v[:,0],v[:,0]-v[:,1],v[:,1]-v[:,2],v[:,2]];j1=j.copy();j1[np.arange(len(j)),o[:,0]]+=1;j2=j1.copy();j2[np.arange(len(j)),o[:,1]]+=1
 out=X.copy();V=np.stack([W[a[:,0],a[:,1],a[:,2]]for a in [j,j1,j2,j+1]],1);out[ok]=np.einsum('ij,ijk->ik',w,V);return out
Y=apply(X);raw=(Y*S).astype('<f4');sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);p=X[pins[sel]].copy()
for o,k in [(1,'scapula'),(2,'humerus')]:
 hit=owners[sel]==o;p[hit]=transform(r[k],p[hit])
expected=(p*S).astype('<f4');err=np.linalg.norm(raw[pins[sel]].astype(float)-expected.astype(float),axis=1)/S;assert err.max(initial=0)<1e-5
raw[pins[sel]]=expected;assert np.array_equal(raw[pins[sel]],expected)
stem=f'harmonic-{mode}-{angle:.9g}';out=D/(stem+'.npz');np.savez_compressed(out,origin=lo,step=h,mapped=W,sourceShape=n,position=raw,sourceSHA=H(X0.tobytes()));(D/(stem+'.f32')).write_bytes(raw.tobytes())
r={'scope':__doc__,'mode':mode,'angle':angle,'mu':mu,'neutralGridSHA':H(W0.tobytes()),'candidateGridSHA':H(W.tobytes()),'gridShape':n.tolist(),'maxNodeIncrementMm':float(np.linalg.norm(Z-flat,axis=1).max()),'ownerPositionNumericExact':True,'ownerPreEncodingMaxMm':float(err.max(initial=0)),'fixedHNodes':len(Hidx),'fixedScapNodes':len(Aidx),'stationaryGeometryNodes':len(T),'returnZeroDoesNotAlterReference':True,'candidateSHA':H(raw.tobytes()),'releaseReady':False}
(D/(stem+'.json')).write_text(json.dumps(r,indent=2));print(r,flush=True)
