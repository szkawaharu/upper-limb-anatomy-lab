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

# Common angular flow of the smooth invariant axis field, attenuated
# only near stationary bone surfaces. All points share the map.
from scipy.ndimage import map_coordinates,spline_filter
G=np.load(D/'neutral-static-grid1130.npz');grid=spline_filter(G['static'].astype(float),order=3);origin=G['lo'];step=float(G['step'])
H0=np.load(D/'neutral-flow-grid1130.npz');hgrid=spline_filter(H0['hum'].astype(float),order=3);ho=H0['lo'];hs=float(H0['step'])
def sdf(p):return map_coordinates(grid,((p-origin)/step).T,order=3,mode='constant',cval=25.,prefilter=False)
def hum(p):return map_coordinates(hgrid,((p-ho)/hs).T,order=3,mode='constant',cval=60.,prefilter=False)
def smooth(t):t=np.clip(t,0,1);return t*t*(3-2*t)
def pos(X,a):
 y=X-center;p=y@axis;return y*np.cos(a[:,None])+np.cross(axis,y)*np.sin(a[:,None])+p[:,None]*axis*(1-np.cos(a[:,None]))+center
def flow(X,w,protect,fade,n):
 sel=w>0;x=X[sel];w=w[sel];y=x-center;proj=y@axis;perp=y-proj[:,None]*axis;cross=np.cross(axis,y);par=proj[:,None]*axis+center;a=np.zeros(len(x))
 def f(v):
  p=perp*np.cos(v[:,None])+cross*np.sin(v[:,None])+par
  return theta*w*smooth((sdf(p)-protect)/fade)
 dt=1/n
 for i in range(n):
  k1=f(a);k2=f(a+dt*k1/2);k3=f(a+dt*k2/2);k4=f(a+dt*k3);a+=dt*(k1+2*k2+2*k3+k4)/6
 out=np.zeros(len(X));out[sel]=a;return out
rows=[];data=json.load(open(D/'neutral-axis-field1130.json'))['rows'];cfgs=[('fixed',15.,1.0,12.),('fixed',15.,1.0,22.),('fixed',25.,1.,12.),('fixed',25.,1.,22.),('fixed',25.,2.,8.),('slide',25.,1.,12.),('slide',30.,1.,12.),('slide',30.,1.,22.)]
for j,(mode,rad,protect,fade) in enumerate(cfgs):
 c=next(r for r in data if r['mode']==mode and r['coreRadiusMm']==rad and r['style']=='margin');g=rz@np.asarray(c['direction']);w=smooth((g-c['low'])/(c['high']-c['low']));aa=flow(X,w,protect,fade,24);z=pos(X,aa);raw=(z*S).astype('<f4');sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);exp=exact_pins(sel);error=N(raw[pins[sel]].astype(float)-exp.astype(float))/S;exact=np.array_equal(raw[pins[sel]],exp);print('pins',j,mode,exact,error.max(),flush=True)
 if not exact:continue
 assert np.array_equal(raw[sa],raw[sb]);m0=quality(raw.astype(float)/S);pd=N(raw[pairs[:,0]].astype(float)-raw[pairs[:,1]].astype(float))/S;ds=np.maximum(-sdf(z),0)-np.maximum(-sdf(X),0);dh=np.maximum(-hum(pos(X,aa-theta)),0)-np.maximum(-hum(X),0)
 p=D/f'axis-masked-{j}1130.f32';p.write_bytes(raw.tobytes());row={'config':j,'mode':mode,'radius':rad,'protect':protect,'fade':fade,'fixedExact':True,'shape':m0,'pairUpper':int((pd>2*dist+.0001).sum()),'pairLower':int((pd<.5*dist-.0001).sum()),'gridHumExtra':int((dh>.1).sum()),'gridStaticExtra':int((ds>.1).sum()),'file':p.name,'sha':H(raw.tobytes())};rows.append(row);print(row,flush=True);(D/'neutral-axis-masked1130.json').write_text(json.dumps({'scope':'Injective smooth common angular flow, non-volume-preserving, sampled fields and discrete geometry only.','rows':rows,'releaseReady':False},indent=2))
