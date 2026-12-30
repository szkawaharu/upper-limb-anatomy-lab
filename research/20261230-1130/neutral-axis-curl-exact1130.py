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

# Divergence-free planar Hamiltonian flow with axis-parallel vector
# potential psi. Exact analytical velocity is curl(psi*n); no volume
# claim for discretized integration or triangle mesh. Static SDF spline
# gradient is the derivative of the same scalar interpolation.
from scipy.ndimage import spline_filter
from scipy.interpolate import PchipInterpolator
G=np.load(D/'neutral-static-grid1130.npz');coef=spline_filter(G['static'].astype(float),order=3,mode='mirror');origin=G['lo'];step=float(G['step']);shape=np.array(coef.shape);high=origin+(shape-1)*step
H0=np.load(D/'neutral-flow-grid1130.npz');from scipy.ndimage import map_coordinates
hgrid=spline_filter(H0['hum'].astype(float),order=3);ho=H0['lo'];hs=float(H0['step'])
def hum(p):return map_coordinates(hgrid,((p-ho)/hs).T,order=3,mode='constant',cval=60.,prefilter=False)
def spline(p,gradient=True):
 q=(p-origin)/step;i=np.floor(q).astype(int);t=q-i;valid=((i>=1)&(i<shape-2)).all(1);inds=np.flatnonzero(valid);d=np.full(len(p),25.);grad=np.zeros_like(p)
 if not len(inds):return d,grad
 j=i[inds];u=t[inds];a=[];b=[]
 for k in range(3):
  t0=u[:,k];a.append(np.stack([(1-t0)**3,(3*t0**3-6*t0**2+4),(-3*t0**3+3*t0**2+3*t0+1),t0**3],1)/6);b.append(np.stack([-3*(1-t0)**2,9*t0**2-12*t0,-9*t0**2+6*t0+3,3*t0**2],1)/(6*step))
 z=np.zeros(len(j));g=np.zeros((len(j),3))
 for l in range(4):
  for m in range(4):
   for n in range(4):
    v=coef[j[:,0]+l-1,j[:,1]+m-1,j[:,2]+n-1];w=a[0][:,l]*a[1][:,m]*a[2][:,n];z+=v*w
    if gradient:
     g[:,0]+=v*b[0][:,l]*a[1][:,m]*a[2][:,n];g[:,1]+=v*a[0][:,l]*b[1][:,m]*a[2][:,n];g[:,2]+=v*a[0][:,l]*a[1][:,m]*b[2][:,n]
 d[inds]=z;grad[inds]=g;return d,grad
def smooth(t):q=np.clip(t,0,1);return q*q*(3-2*q)
def dsm(t):q=np.clip(t,0,1);return 6*q*(1-q)
def potential(r,z,c):
 ar,az=c['direction'];L=(c['high']-c['low'])/(-ar);R=(az*z-c['low'])/(-ar);t=(R-r)/L;q=np.clip(t,0,1);i1=q**3-.5*q**4;i2=.75*q**4-.4*q**5;u=np.maximum(t-1,0);i1+=u;i2+=u+.5*u*u;psi=theta*L*(R*i1-L*i2);return psi,t
def fields(x,c,gauge,protect,fade,gate):
 y=x-center;z=y@axis;perp=y-z[:,None]*axis;r=N(perp);rhat=perp/np.maximum(r[:,None],1e-10);psi,t=potential(r,z,c);w=smooth(t);base=theta*w[:,None]*np.cross(axis,y)
 if gauge is not None:
  val=gauge(z);B=smooth(t/gate);dB=dsm(t/gate)/gate*(c['direction'][0]/(c['high']-c['low']));psi1=B*(psi-val)
  u=B[:,None]*base+(psi-val)[:,None]*dB[:,None]*np.cross(rhat,axis)
 else:psi1=psi;u=base
 d,g=spline(x);q=(d-protect)/fade;P=smooth(q);dP=dsm(q)/fade
 return P[:,None]*u+psi1[:,None]*dP[:,None]*np.cross(g,axis)
def integrate(X,c,gauge,protect,fade,gate,steps,sign=1):
 # Potential zero for all r,z with g<=low. Some radial drift can reach
 # that boundary; full map unique and stopped there.
 y=X-center;r=N(y-(y@axis)[:,None]*axis);g=np.c_[r,y@axis]@np.asarray(c['direction']);sel=g>c['low'];x=X[sel].copy();dt=sign/steps
 for i in range(steps):
  k1=fields(x,c,gauge,protect,fade,gate);k2=fields(x+dt*k1/2,c,gauge,protect,fade,gate);k3=fields(x+dt*k2/2,c,gauge,protect,fade,gate);k4=fields(x+dt*k3,c,gauge,protect,fade,gate);x+=dt*(k1+2*k2+2*k3+k4)/6
 out=X.copy();out[sel]=x;return out
def makegauge(c,protect,fade):
 dd,_=spline(X,False);psi,t=potential(rz[:,0],rz[:,1],c);sel=(t>0)&(dd>protect-1)&(dd<protect+fade+1)
 zs=rz[sel,1];ps=psi[sel];edges=np.arange(np.floor(zs.min()/10)*10,np.ceil(zs.max()/10)*10+11,10);rr=[]
 for a,b in zip(edges[:-1],edges[1:]):
  ix=(zs>=a)&(zs<b)
  if ix.sum()>=5:rr.append([(a+b)/2,float(np.median(ps[ix]))])
 vals=np.array(rr);interp=PchipInterpolator(vals[:,0],vals[:,1],extrapolate=False)
 return lambda z:interp(np.clip(z,vals[0,0],vals[-1,0])),vals
rows=[];D0=json.load(open(D/'neutral-axis-field1130.json'))['rows']
for j,(mode,rad,useg,protect,fade,gate) in enumerate([('fixed',15.,True,1.,15.,.35),('slide',25.,True,1.,15.,.35)]):
 c=next(r for r in D0 if r['mode']==mode and r['coreRadiusMm']==rad and r['style']=='margin');ga,gaugeVals=makegauge(c,protect,fade)if useg else(None,None);start=__import__('time').monotonic();z=integrate(X,c,ga,protect,fade,gate,12);raw=(z*S).astype('<f4');sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);exp=exact_pins(sel);err=N(raw[pins[sel]].astype(float)-exp.astype(float))/S;exact=np.array_equal(raw[pins[sel]],exp)
 if not exact:
  # Repeat finer integration only for exact F32 owner requirement.
  z=integrate(X,c,ga,protect,fade,gate,24);raw=(z*S).astype('<f4');err=N(raw[pins[sel]].astype(float)-exp.astype(float))/S;exact=np.array_equal(raw[pins[sel]],exp)
 print('pins',j,exact,err.max(),flush=True)
 # True model owners follow their analytically prescribed rigid
 # trajectory. The approximate RK integrator is not a hard owner
 # constraint. Only allow sub-1e-5mm integration rounding; encode the
 # exact owner values in the discrete mesh and independently audit it.
 snap=float(err.max());trajectoryError=0.
 for tt in np.linspace(0,1,9):
  pp=X[pins[sel]].copy();isHum=owners[sel]==2;pp[isHum]=Rotation.from_rotvec(axis*theta*tt).apply(pp[isHum]-center)+center
  vv=fields(pp,c,ga,protect,fade,gate);ideal=np.zeros_like(pp);ideal[isHum]=theta*np.cross(axis,pp[isHum]-center);trajectoryError=max(trajectoryError,float(N(vv-ideal).max()))
 if snap>1e-5 or trajectoryError>1e-8:print('owner mismatch rejected',snap,trajectoryError,flush=True);continue
 raw[pins[sel]]=exp;assert np.array_equal(raw[pins[sel]],exp)
 assert np.array_equal(raw[sa],raw[sb]);m0=quality(raw.astype(float)/S);pd=N(raw[pairs[:,0]].astype(float)-raw[pairs[:,1]].astype(float))/S;ds=np.maximum(-spline(z,False)[0],0)-np.maximum(-spline(X,False)[0],0)
 # H inverse for posed point, matching source hum rigid motion.
 r0=rig['humerus'];z0=Rotation.from_quat(r0['q']).inv().apply(z-np.asarray(r0['p'])/S)+center;dh=np.maximum(-hum(z0),0)-np.maximum(-hum(X),0)
 p=D/f'curl-axis-exact-{j}1130.f32';p.write_bytes(raw.tobytes());row={'config':j,'mode':mode,'radius':rad,'gauge':useg,'gaugeSamples':gaugeVals.tolist()if useg else None,'protect':protect,'fade':fade,'gate':gate,'fixedExact':True,'maxOwnerIntegrationRoundoffMm':snap,'sampledOwnerVelocityResidualMm':trajectoryError,'shape':m0,'pairUpper':int((pd>2*dist+.0001).sum()),'pairLower':int((pd<.5*dist-.0001).sum()),'gridHumExtra':int((dh>.1).sum()),'gridStaticExtra':int((ds>.1).sum()),'maxMotionMm':float(N(z-X).max()),'file':p.name,'sha':H(raw.tobytes()),'seconds':__import__('time').monotonic()-start};rows.append(row);print(row,flush=True);(D/'neutral-axis-curl-exact1130.json').write_text(json.dumps({'scope':'Common analytic divergence-free velocity from scalar axis streamfunction and static distance protection. Discrete contact and geometry independently required.','rows':rows,'releaseReady':False},indent=2))
