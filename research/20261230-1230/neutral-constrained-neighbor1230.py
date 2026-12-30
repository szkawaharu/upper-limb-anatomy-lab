"""Constrained shared piecewise-affine map of source geometry.
Fit prior bone-safe target with exact owner corners. Convex Frobenius and trace constraints
per-tetra bound on displacement gradient is imposed by ADMM;
independent actual gradient/positive determinant and shape checks.
Bone contact remains a separate reference-relative audit."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys
from scipy.sparse import coo_matrix,vstack,diags
from scipy.sparse.linalg import lsmr,splu
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');D=Path('../../work1230/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');r=json.load(open('../../work1100/results/rig-low-full1100.json'))['0']['humerus'];rot=Rotation.from_quat(r['q']);p0=np.array(r['p'])/S;r0=np.array(r['rest'])/S;sd=np.load('../../work1100/results/neutral-humerus-distance-fixed1100.npz')['sourceSigned'];h=float(sys.argv[1]);lam=float(sys.argv[2]);mode=sys.argv[3];rho=float(sys.argv[4]);limit=float(sys.argv[5]);iters=int(sys.argv[6]);tau=float(sys.argv[7]);Y=np.fromfile(f'../../work1100/results/low-humerus-all-{mode}-30-1100.f32','<f4').reshape(-1,3).astype(float)/S;delta=Y-X;active=N(delta)>1e-5;pts=X[active];phase=np.array(json.load(open('../../work1200/results/grid-phase-diagnostic1200.json'))['selected']['phaseMm']);lo=np.floor((pts.min(0)-5*h-phase)/h)*h+phase;hi=np.ceil((pts.max(0)+5*h-phase)/h)*h+phase;n=np.rint((hi-lo)/h).astype(int)+1;ng=int(np.prod(n));print('grid',n,ng,'targetMoved',active.sum(),flush=True)
node=np.stack(np.meshgrid(*[lo[i]+np.arange(n[i])*h for i in range(3)],indexing='ij'),-1).reshape(-1,3)
def corners(x):
 t=(x-lo)/h;i=np.floor(t).astype(int);valid=((i>=0)&(i<n-1)).all(1);u=t-i;order=np.argsort(-u,axis=1);uu=np.take_along_axis(u,order,1);w=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];j1=i.copy();j1[np.arange(len(i)),order[:,0]]+=1;j2=j1.copy();j2[np.arange(len(i)),order[:,1]]+=1;ids=np.zeros((len(i),4),int)
 for k,a in enumerate([i,j1,j2,i+1]):ids[valid,k]=np.ravel_multi_index(a[valid].T,tuple(n))
 w[~valid]=0;return ids,w,valid
I,W,valid=corners(X);assert active.sum()==(valid&active).sum()
# Fixed owner corners, exact affine H or identity, plus near humeral
# source surface core 1.5mm as geometric rigid prior (no other owner).
sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);fixed=pins[sel&(owners!=2)];hum=pins[owners==2];core=np.unique(np.r_[hum,np.flatnonzero(sd<=1.5)]);assert valid[core].all();hidx=np.unique(I[core].ravel());tidx=np.unique(I[fixed[valid[fixed]]].ravel());
# Only cubes touching reference bone-depth witness faces are added
# to a geometric rigid co-motion support. No owner records are altered.
witness=Path(sys.argv[8]);wr=json.load(open(witness));fr=next(r for r in wr['rows'] if r['bone']=='humerus')['restRelative']['violationIDs'];add=[]
for fid in fr:
 pts=X[F[fid]]
 low=np.floor((pts.min(0)-lo)/h).astype(int);high=np.floor((pts.max(0)-lo)/h).astype(int)
 assert (low>=0).all() and (high<n-1).all()
 for idx in itertools.product(*(range(low[j],high[j]+2)for j in range(3))):add.append(np.ravel_multi_index(idx,tuple(n)))
extra=np.setdiff1d(np.unique(add),hidx);hidx=np.unique(np.r_[hidx,extra]);print('geometric witness supports',len(fr),len(extra),flush=True)
# Geometric stationary co-motion support for exact remaining serratus
# witness original faces only. The original lat surface at these faces
# is separated from the actual stock serratus pose; the fitted exact
# map's tiny leakage introduced contact. Keep source owner metadata intact.
nr=json.load(open(D/f'phase-compact-{mode}-exact-residual1230.json'));sfaces=sorted({r['parent'][0]for r in nr['rows']if r['kind']=='serratus' and r['exactMapType']!='separated' and r['originalLatVsPosedStockType']=='separated'});sta=[]
for fid in sfaces:
 pts=X[F[fid]];low=np.floor((pts.min(0)-lo)/h).astype(int);high=np.floor((pts.max(0)-lo)/h).astype(int)
 assert (low>=0).all()and(high<n-1).all()
 for idx0 in itertools.product(*(range(low[j],high[j]+2)for j in range(3))):sta.append(np.ravel_multi_index(idx0,tuple(n)))
extraStatic=np.setdiff1d(np.unique(sta),tidx);tidx=np.unique(np.r_[tidx,extraStatic]);print('stationary witness support',sfaces,'nodes',extraStatic.tolist(),flush=True)
assert not np.intersect1d(hidx,tidx).size
coords=np.stack(np.unravel_index(np.arange(ng),tuple(n)),1);boundary=((coords==0)|(coords==n-1)).any(1);assert not boundary[hidx].any();locked=boundary.copy();locked[hidx]=True;locked[tidx]=True;v=np.zeros_like(node);v[hidx]=rot.apply(node[hidx]-r0)+p0-node[hidx];free=np.flatnonzero(~locked);mp=np.full(ng,-1,int);mp[free]=np.arange(len(free));print('fixedH nodes',len(hidx),'fixed0',len(tidx),'free',len(free),flush=True)
ix=I[valid];w=W[valid];rr=np.repeat(np.arange(len(ix)),4);cc=ix.ravel();vv=w.ravel();B=coo_matrix((vv,(rr,cc)),shape=(len(ix),ng)).tocsr()
# Normalize data weight per source point; nearer exact source contact
# references receive higher weight. Stationary far nodes regularize.
ws=np.ones(len(ix));ws[sd[valid]<5]=3.;ws[~active[valid]]=2.;Bw=diags(np.sqrt(ws))@B
strides=np.array([n[1]*n[2],n[2],1]);E=[]
for a in range(3):
 i=np.flatnonzero(coords[:,a]<n[a]-1);E.append(np.c_[i,i+strides[a]])
E=np.concatenate(E);rows=np.repeat(np.arange(len(E)),2);cols=E.ravel();L=coo_matrix((np.tile([1.,-1.],len(E)),(rows,cols)),shape=(len(E),ng)).tocsr()
# Use second spatial difference penalty to avoid sharp coefficient
# discontinuities while retaining source target fit. Compact boundary.
# Each Freudenthal tetra has one path-edge along each axis: its
# directional derivative is this difference divided by h.
cell=np.arange(ng).reshape(*n)[:-1,:-1,:-1].ravel()
tetEdges=[]
for perm in itertools.permutations(range(3)):
 i=cell.copy();edge=np.empty((len(cell),3,2),int)
 for ax in perm:
  edge[:,ax,0]=i;edge[:,ax,1]=i+strides[ax];i=i+strides[ax]
 tetEdges.append(edge)
TE=np.concatenate(tetEdges);nt=len(TE)
rr=np.repeat(np.arange(nt*3),2);G=coo_matrix((np.tile([-1/h,1/h],nt*3),(rr,TE.ravel())),shape=(nt*3,ng)).tocsr();Gf=G[:,free]
# Normal matrix for least-squares objective and ADMM. Scaling rho is
# separate from threshold. No owner node is an optimization variable.
reg=lam**.5*L;M=vstack([Bw[:,free],reg[:,free]],format='csr');rhs=np.r_[np.sqrt(ws)[:,None]*delta[valid]-Bw@v,-reg@v]
g0=(G@v);b0=M.T@rhs;A=(M.T@M+rho*(Gf.T@Gf)).tocsc();fac=splu(A);print('factorized',nt,len(free),A.nnz,flush=True)
# Starting projection includes fixed terms. Projection onto per-tetra
# Frobenius ball is convex, avoids arbitrary flips and per-muscle warps.
def project(a):
 a=a.reshape(nt,3,3);mag=np.linalg.norm(a,axis=(1,2));q=a*np.minimum(1.,limit/np.maximum(mag,1e-30))[:,None,None]
 trace=np.trace(q,axis1=1,axis2=2);bad=np.abs(trace)>tau
 if bad.any():
  aa=a[bad];tr=np.trace(aa,axis1=1,axis2=2);d=aa-tr[:,None,None]/3*np.eye(3);want=np.clip(tr,-tau,tau);rad=np.sqrt(limit**2-want**2/3);d*=np.minimum(1.,rad/np.maximum(np.linalg.norm(d,axis=(1,2)),1e-30))[:,None,None];q[bad]=d+want[:,None,None]/3*np.eye(3)
 return q.reshape(-1,3)

z=project(g0);u=np.zeros_like(z);prev=None;hist=[]
for k in range(iters):
 vf=fac.solve(b0+rho*(Gf.T@(z-u-g0)));g=Gf@vf+g0;old=z;z=project(g+u);u+=g-z
 if k%10==0 or k==iters-1:
  fn=np.linalg.norm(g.reshape(nt,3,3),axis=(1,2));dmax=float(fn.max());pr=float(np.max(np.linalg.norm((g-z).reshape(nt,3,3),axis=(1,2))));du=float(np.max(np.abs(z-old)));err=N(Bw[:,free]@vf - rhs[:len(ix)])
  row={'iteration':k+1,'frobeniusMaximum':dmax,'primalMax':pr,'dualMax':du,'weightedRms':float(np.sqrt(np.mean(err*err)))};hist.append(row);print(row,flush=True)
  if pr<1e-6 and du<1e-6:break
v[free]=vf;Ymesh=node+v
new=X.copy();new[valid]=np.einsum('ij,ijk->ik',w,Ymesh[ix]);raw=(new*S).astype('<f4');p=X[pins[sel]].copy();p[owners[sel]==2]=rot.apply(p[owners[sel]==2]-r0)+p0
ex=(p*S).astype('<f4');err=N(raw[pins[sel]].astype(float)-ex.astype(float))/S;assert err.max()<1e-5;raw[pins[sel]]=ex
# Check actual stored coordinates independently, not ADMM target.
grid=Ymesh.reshape(*n,3);assert np.array_equal(Ymesh[boundary],node[boundary]);GD=(Ymesh[TE[:,:,1]]-Ymesh[TE[:,:,0]])/h
J=GD.transpose(0,2,1);gg=J-np.eye(3);sv=np.linalg.svd(J,compute_uv=False);ss=np.linalg.svd(gg,compute_uv=False);det=np.linalg.det(J);frob=np.linalg.norm(gg,axis=(1,2))
# Full original surface straight-chord audit (not conforming yet).
z=raw.astype(float)/S;a=X[F];b=z[F];er=N(b-b[:,[1,2,0]])/N(a-a[:,[1,2,0]]);ar=N(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]))/N(np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]))
bb=a[:,1]-a[:,0];cc=a[:,2]-a[:,0];ll=N(bb);dd=(cc*(bb/ll[:,None])).sum(1);hh=N(np.cross(bb,cc))/ll
JJ=np.stack([(b[:,1]-b[:,0])/ll[:,None],(b[:,2]-b[:,0]-dd[:,None]*(b[:,1]-b[:,0])/ll[:,None])/hh[:,None]],axis=2);sss=np.linalg.svd(JJ,compute_uv=False)
stem=f'constrained-neighbor-{mode}-{h:g}-{lam:g}-{rho:g}-{limit:g}-{tau:g}1200';out=D/(stem+'.npz');np.savez_compressed(out,origin=lo,step=h,mapped=grid,sourceShape=n,position=raw,sourceSHA=H(rd('sourceFloat32').tobytes()));(D/(stem+'.f32')).write_bytes(raw.tobytes())
row={'scope':__doc__,'mode':mode,'step':h,'lambda':lam,'rho':rho,'limit':limit,'gridShape':n.tolist(),'phaseMm':phase.tolist(),'tetCount':nt,'fixedHumNodes':len(hidx),'geometricWitnessFaces':fr,'addedGeometricNodes':extra.tolist(),'fixedStaticNodes':len(tidx),'geometricStationaryWitnessFaces':sfaces,'addedStationaryGeometricNodes':extraStatic.tolist(),'tetMinDet':float(det.min()),'tetMaxDet':float(det.max()),'tetNonpositive':int((det<=0).sum()),'tetVolumeBad':int(((det<.5)|(det>2)).sum()),'tetDirectionBad':int(((sv[:,0]>2)|(sv[:,2]<.5)).sum()),'tetMinSingular':float(sv[:,2].min()),'tetMaxSingular':float(sv[:,0].max()),'actualFrobeniusMax':float(frob.max()),'traceMaxAbs':float(np.max(np.abs(np.trace(gg,axis1=1,axis2=2)))), 'traceLimit':tau,'actualSpectralDisplacementMax':float(ss[:,0].max()),'exactOuterBoundary':True,'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'directionBad':int(((sss[:,0]>2)|(sss[:,1]<.5)).sum()),'targetErrorQuantileMm':np.quantile(N(z-Y),[.5,.9,.95,1]).tolist(),'maxPinRoundoffMm':float(err.max()),'sha':H(raw.tobytes()),'mappedSHA':H(grid.tobytes()),'history':hist,'releaseReady':False};(D/(stem+'.json')).write_text(json.dumps(row,indent=2));print(row,flush=True)
