"""Common ambient axis twist at original control neutral.
If theta=theta(r,z), r and z are invariant under this rotation; the map
has an explicit inverse and unit determinant in cylindrical coordinates.
Owner and seam positions exact, no extra hard attachments. Straight
Float32 triangles and all-body collision still require independent audits."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');D=Path('../../work1130/results');R=Path('research');S=.00555;m=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');a0=np.load(D/'neutral-axis-coordinates1130.npz');rz=a0['rz'];axis=a0['axis'];center=a0['center'];theta=float(a0['theta']);y=X-center;rig=json.load(open('../../work1100/results/rig-low-full1100.json'))['0'];SDF=np.load('../../work1100/results/neutral-humerus-distance-fixed1100.npz');assert str(SDF['sourceSHA'])==H(rd('sourceFloat32').tobytes());sd=SDF['sourceSigned']
# Fixed reference geometry, precise local 3x2 material gradients.
A=X[F];edges=N(A-A[:,[1,2,0]]);B=A[:,1]-A[:,0];C=A[:,2]-A[:,0];l=N(B);u=B/l[:,None];projB=(C*u).sum(1);h=N(np.cross(B,C))/l;ar=l*h/2;assert l.min()>1e-8 and h.min()>1e-8
parts=[0,1,2,3,4,5,6,7,8,9];fparts={k:F[(labels[F]==k).all(1)]for k in parts}
def vol(v,f):
 q=v[f]-v[np.unique(f)].mean(0);return float(np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6)
def quality(v):
 t=v[F];e=N(t-t[:,[1,2,0]])/edges;aa=N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/(2*ar);J=np.stack([(t[:,1]-t[:,0])/l[:,None],(t[:,2]-t[:,0]-projB[:,None]*(t[:,1]-t[:,0])/l[:,None])/h[:,None]],axis=2);s=np.linalg.svd(J,compute_uv=False);return {'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((aa<.5)|(aa>2)).sum()),'directionBad':int(((s[:,0]>2)|(s[:,1]<.5)).sum()),'minSingular':float(s[:,1].min()),'maxSingular':float(s[:,0].max()),'partVolumeRatio':{k:vol(v,f)/vol(X,f) for k,f in fparts.items()if abs(vol(X,f))>1e-12 and k in [0,7,8,9]}}
# Existing exact source relative pair set, plus 70 source-coincident seams.
from scipy.spatial import cKDTree
pairs=[]
for i,k in enumerate([0,7,8,9]):
 for l0 in [0,7,8,9][i+1:]:
  A0=np.flatnonzero(labels==k);B0=np.flatnonzero(labels==l0)
  for a,b in [(A0,B0),(B0,A0)]:
   d,j=cKDTree(X[b]).query(X[a]);ok=(d>1e-5)&(d<=2);pairs.append(np.c_[a[ok],b[j[ok]]])
pairs=np.unique(np.sort(np.concatenate(pairs),axis=1),axis=0);dist=N(X[pairs[:,0]]-X[pairs[:,1]])
sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'))['coincidentSourceCoordinates'];sa=np.flatnonzero(labels==0)[sup['0']];sb=np.flatnonzero(labels==9)[sup['9']];d,j=cKDTree(X[sb]).query(X[sa]);assert d.max()==0;sb=sb[j]
def exact_pins(sel):
 p=X[pins[sel]].copy()
 for ow,name in [(1,'scapula'),(2,'humerus')]:
  v=owners[sel]==ow;t=rig[name];p[v]=Rotation.from_quat(t['q']).apply(p[v]-np.array(t['rest'])/S)+np.array(t['p'])/S
 return (p*S).astype('<f4')

# Time-dependent angular ODE d(delta)/dt = theta * mask(t,x), with
# fixed r,z exactly. Smooth scalar angular flow is injective (unique
# solutions); unlike axis-invariant twist its Jacobian need not be 1.
# Bone-distance grids are an optimization oracle only.
from scipy.ndimage import map_coordinates,spline_filter
g=np.load(D/'neutral-flow-grid1130.npz');gridHum=spline_filter(g['hum'].astype(float),order=3);gridStatic=spline_filter(g['static'].astype(float),order=3);origin=g['lo'];step=float(g['step']);rv=g['rv'];assert np.max(abs(rv-axis*theta))<1e-12
P0=np.array(rig['humerus']['p'])/S;assert N(P0-center)<1e-10
def sample(grid,x,cval):return map_coordinates(grid,((x-origin)/step).T,order=3,mode='constant',cval=cval,prefilter=False)
def smooth(t):t=np.clip(t,0,1);return t*t*(3-2*t)
def rotpos(x,ang):
 rel=x-center;proj=rel@axis;return rel*np.cos(ang[:,None])+np.cross(axis,rel)*np.sin(ang[:,None])+proj[:,None]*axis*(1-np.cos(ang[:,None]))+center
def flow(x,core,outer,protect,fade,nstep,d0=None,t0=0.,t1=1.):
 # y0 coordinates retained, angular accumulation only. Evaluate humeral
 # core in co-moving source coordinates and other bones in world.
 sel=(sample(gridHum,x,60)<outer+30) | (N(x-center)<5);x0=x[sel];a=np.zeros(len(x0))if d0 is None else d0[sel].copy()
 rel=x0-center;cross=np.cross(axis,rel);perp=rel-(rel@axis)[:,None]*axis;par=(rel@axis)[:,None]*axis+center
 def pos(v):return perp*np.cos(v[:,None])+cross*np.sin(v[:,None])+par
 def f(t,v):
  wh=1-smooth((sample(gridHum,pos(v-theta*t),60)-core)/(outer-core))
  ws=smooth((sample(gridStatic,pos(v),25)-protect)/fade)
  return theta*wh*ws
 dt=(t1-t0)/nstep
 for i in range(nstep):
  t=t0+i*dt;k1=f(t,a);k2=f(t+dt/2,a+dt*k1/2);k3=f(t+dt/2,a+dt*k2/2);k4=f(t+dt,a+dt*k3);a+=dt*(k1+2*k2+2*k3+k4)/6
 out=np.zeros(len(x))if d0 is None else d0.copy();out[sel]=a;return out
# Check whether exact intended humeral owner trajectories are all in
# mask plateau. Report any conflict rather than overriding them.
ph=pins[owners==2];sstatic=[]
for t in np.linspace(0,1,17):sstatic.append(sample(gridStatic,rotpos(X[ph],np.full(len(ph),theta*t)),25))
sstatic=np.array(sstatic);sh=sample(gridHum,X[ph],60);print('hum owner source approx distance max',sh.max(),'static along arc minimum',sstatic.min(),flush=True)
# Other true pins must stay at source for this neutral control (scap
# actual tiny q roundoff gives same F32 world position).
assert np.array_equal((X[pins[owners!=2]]*S).astype('<f4'),exact_pins(owners!=2))
rows=[]
configs=[(10.,35.,.8,8.),(15.,45.,.8,8.),(20.,45.,.8,8.),(25.,50.,.8,8.),(20.,50.,1.5,12.),(25.,50.,1.5,12.),(20.,50.,.8,16.),(25.,50.,.8,16.),(25.,55.,.8,6.)]
for i,(core,outer,protect,fade) in enumerate(configs):
 start=__import__('time').monotonic();aa=flow(X,core,outer,protect,fade,16);v0=rotpos(X,aa);raw=(v0*S).astype('<f4');exp=exact_pins(np.ones(len(pins),bool));pinErr=N(raw[pins].astype(float)-exp.astype(float))/S
 if not np.array_equal(raw[pins],exp):
  row={'config':i,'core':core,'outer':outer,'protect':protect,'fade':fade,'fixedExact':False,'pinMaxErrorMm':float(pinErr.max()),'pinMismatch':int(np.any(raw[pins]!=exp,axis=1).sum()),'releaseReady':False};rows.append(row);print(row,flush=True);continue
 assert np.array_equal(raw[sa],raw[sb]);v=raw.astype(float)/S;m0=quality(v);pd=N(v[pairs[:,0]]-v[pairs[:,1]])
 # Approximate signed depth residual, all near-grid samples; exact full
 # atlas triangles must be independently tested.
 sd0=sample(gridHum,X,60);sd1=sample(gridHum,rotpos(X,aa-theta),60);st0=sample(gridStatic,X,25);st1=sample(gridStatic,v0,25)
 dh=np.maximum(-sd1,0)-np.maximum(-sd0,0);ds=np.maximum(-st1,0)-np.maximum(-st0,0)
 p=D/f'flow-neutral-{i}1130.f32';p.write_bytes(raw.tobytes())
 row={'config':i,'core':core,'outer':outer,'protect':protect,'fade':fade,'fixedExact':True,'shape':m0,'pairUpper':int((pd>2*dist+.0001).sum()),'pairLower':int((pd<.5*dist-.0001).sum()),'gridHumExtraVertices':int((dh>.1).sum()),'gridStaticExtraVertices':int((ds>.1).sum()),'gridHumExtraMax':float(dh.max(initial=0)),'gridStaticExtraMax':float(ds.max(initial=0)),'maxMotionMm':float(N(v-X).max()),'moved':int(np.any(raw!=rd('sourceFloat32'),1).sum()),'file':p.name,'sha':H(raw.tobytes()),'seconds':__import__('time').monotonic()-start};rows.append(row);print(row,flush=True)
 (D/'neutral-angular-flow1130.json').write_text(json.dumps({'scope':'Smooth time-dependent circle flow, no claim of volume preservation. Exact original owner position check and separate geometric audits required.','ownerStaticArcMin':float(sstatic.min()),'ownerHumMax':float(sh.max()),'rows':rows,'releaseReady':False},indent=2))
(D/'neutral-angular-flow1130.json').write_text(json.dumps({'scope':'Smooth time-dependent circle flow, no claim of volume preservation. Exact original owner position check and separate geometric audits required.','ownerStaticArcMin':float(sstatic.min()),'ownerHumMax':float(sh.max()),'rows':rows,'releaseReady':False},indent=2))
