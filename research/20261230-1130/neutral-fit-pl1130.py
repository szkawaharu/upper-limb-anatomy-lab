"""Fit one shared PL ambient grid to previous bone-depth-safe neutral
transport. Fixed true owners exact; all source sites share same map.
Near-humerus co-motion is geometric support, not added anatomical
attachments. Positive tetrahedron and exact contact proof separate."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys
from scipy.sparse import coo_matrix,vstack,diags
from scipy.sparse.linalg import lsmr
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');D=Path('../../work1130/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');r=json.load(open('../../work1100/results/rig-low-full1100.json'))['0']['humerus'];rot=Rotation.from_quat(r['q']);p0=np.array(r['p'])/S;r0=np.array(r['rest'])/S;sd=np.load('../../work1100/results/neutral-humerus-distance-fixed1100.npz')['sourceSigned'];h=float(sys.argv[1]);lam=float(sys.argv[2]);mode=sys.argv[3];Y=np.fromfile(f'../../work1100/results/low-humerus-all-{mode}-30-1100.f32','<f4').reshape(-1,3).astype(float)/S;delta=Y-X;active=N(delta)>1e-5;pts=X[active];lo=np.floor((pts.min(0)-5*h)/h)*h;hi=np.ceil((pts.max(0)+5*h)/h)*h;n=np.rint((hi-lo)/h).astype(int)+1;ng=int(np.prod(n));print('grid',n,ng,'targetMoved',active.sum(),flush=True)
node=np.stack(np.meshgrid(*[lo[i]+np.arange(n[i])*h for i in range(3)],indexing='ij'),-1).reshape(-1,3)
def corners(x):
 t=(x-lo)/h;i=np.floor(t).astype(int);valid=((i>=0)&(i<n-1)).all(1);u=t-i;order=np.argsort(-u,axis=1);uu=np.take_along_axis(u,order,1);w=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];j1=i.copy();j1[np.arange(len(i)),order[:,0]]+=1;j2=j1.copy();j2[np.arange(len(i)),order[:,1]]+=1;ids=np.zeros((len(i),4),int)
 for k,a in enumerate([i,j1,j2,i+1]):ids[valid,k]=np.ravel_multi_index(a[valid].T,tuple(n))
 w[~valid]=0;return ids,w,valid
I,W,valid=corners(X);assert active.sum()==(valid&active).sum()
# Fixed owner corners, exact affine H or identity, plus near humeral
# source surface core 1.5mm as geometric rigid prior (no other owner).
sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);fixed=pins[sel&(owners!=2)];hum=pins[owners==2];core=np.unique(np.r_[hum,np.flatnonzero(sd<=1.5)]);assert valid[core].all();hidx=np.unique(I[core].ravel());tidx=np.unique(I[fixed[valid[fixed]]].ravel());assert not np.intersect1d(hidx,tidx).size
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
reg=lam**.5*L;M=vstack([Bw[:,free],reg[:,free]],format='csr');rhs=np.r_[np.sqrt(ws)[:,None]*delta[valid]-Bw@v,-reg@v];sol=[]
for d in range(3):
 q=lsmr(M,rhs[:,d],atol=1e-8,btol=1e-8,maxiter=400);sol.append(q[0]);print('lsmr',d,q[1],q[2],q[3],flush=True)
v[free]=np.stack(sol,1);Ymesh=node+v;new=X.copy();new[valid]=np.einsum('ij,ijk->ik',w,Ymesh[ix]);raw=(new*S).astype('<f4');p=X[pins[sel]].copy();p[owners[sel]==2]=rot.apply(p[owners[sel]==2]-r0)+p0;ex=(p*S).astype('<f4');err=N(raw[pins[sel]].astype(float)-ex.astype(float))/S;assert err.max()<1e-5;raw[pins[sel]]=ex
grid=Ymesh.reshape(*n,3);base=grid[:-1,:-1,:-1].reshape(-1,3);minDet=float('inf');maxDet=0;minS=float('inf');maxS=0;bad=0
for perm in itertools.permutations(range(3)):
 a=np.zeros(3,int);a[perm[0]]=1;b=a.copy();b[perm[1]]=1;c=np.ones(3,int)
 def block(k):return grid[k[0]:k[0]+n[0]-1,k[1]:k[1]+n[1]-1,k[2]:k[2]+n[2]-1].reshape(-1,3)
 J=np.stack([(block(k)-base)/h for k in [a,b,c]],2)@np.linalg.inv(np.stack([a,b,c],1));d=np.linalg.det(J);s=np.linalg.svd(J,compute_uv=False);minDet=min(minDet,float(d.min()));maxDet=max(maxDet,float(d.max()));minS=min(minS,float(s[:,2].min()));maxS=max(maxS,float(s[:,0].max()));bad+=int((d<=0).sum())
print('grid determinants',minDet,maxDet,'nonpos',bad,'singular',minS,maxS,flush=True)
z=raw.astype(float)/S;a=X[F];b=z[F];er=N(b-b[:,[1,2,0]])/N(a-a[:,[1,2,0]]);ar=N(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]))/N(np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]));p=D/f'fit-pl-{mode}-{h:g}-{lam:g}1130.npz';np.savez_compressed(p,origin=lo,step=h,mapped=grid,sourceShape=n,position=raw);f=D/f'fit-pl-{mode}-{h:g}-{lam:g}1130.f32';f.write_bytes(raw.tobytes());row={'scope':__doc__,'mode':mode,'step':h,'lambda':lam,'gridShape':n.tolist(),'fixedHumNodes':len(hidx),'fixedStaticNodes':len(tidx),'tetMinDet':minDet,'tetMaxDet':maxDet,'tetNonpositive':bad,'tetMinSingular':minS,'tetMaxSingular':maxS,'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'targetErrorQuantileMm':np.quantile(N(z-Y),[.5,.9,.95,1]).tolist(),'maxPinRoundoffMm':float(err.max()),'sha':H(raw.tobytes()),'gridSHA':H(p.read_bytes()),'releaseReady':False};(D/f'fit-pl-{mode}-{h:g}-{lam:g}1130.json').write_text(json.dumps(row,indent=2));print(row,flush=True)
