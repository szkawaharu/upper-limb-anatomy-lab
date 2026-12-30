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
rows=[]
# Axisymmetric separating direction in (r,z). Search orientation on
# immutable source positions. No arbitrary mesh-selected anchor changes.
ang=np.linspace(-np.pi,np.pi,1441);dirs=np.c_[np.cos(ang),np.sin(ang)]
for mode in ['fixed','slide']:
 sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);other=pins[sel&(owners!=2)];hum=pins[owners==2]
 for radius in [15.,25.,30.,35.,40.]:
  core=np.unique(np.r_[hum,np.flatnonzero(sd<=radius)])
  # Compute core/other projection separation per direction in batches.
  margin=[];low=[];hi=[]
  for st in range(0,len(dirs),80):
   t=dirs[st:st+80];lows=(rz[other]@t.T).max(0);his=(rz[core]@t.T).min(0);margin.extend(his-lows);low.extend(lows);hi.extend(his)
  margin=np.array(margin);low=np.array(low);hi=np.array(hi);j=int(np.argmax(margin))
  if margin[j]<=.01:print('no separator',mode,radius,margin[j],flush=True);continue
  # Evaluate analytic maximum shear on source bbox bound for each
  # viable candidate: theta*r*|dw/dg|. Select max margin and a second
  # direction minimizing actual maximum over source vertices.
  vi=np.flatnonzero(margin>max(5,margin[j]*.7));best=None
  for k in vi[::3]:
   g=rz@dirs[k];t=np.clip((g-low[k]-.001)/(margin[k]-.002),0,1); shear=theta*rz[:,0]*6*t*(1-t)/(margin[k]-.002);mx=float(shear.max())
   if best is None or mx<best[0]:best=(mx,int(k))
  for style,k in [('margin',j),('shear',best[1] if best else j)]:
   if style=='shear'and k==j:continue
   g=rz@dirs[k];t=np.clip((g-low[k]-.001)/(margin[k]-.002),0,1);w=t*t*(3-2*t);a=theta*w
   # Rotation about invariant axis, exactly volume-preserving analytic
   # map. Source near-bone samples are transported rigidly, not attached.
   proj=y@axis;z=y*np.cos(a[:,None])+np.cross(axis,y)*np.sin(a[:,None])+proj[:,None]*axis*(1-np.cos(a[:,None]))+center
   raw=(z*S).astype('<f4');exp=exact_pins(sel);exact=bool(np.array_equal(raw[pins[sel]],exp));err=N(raw[pins[sel]].astype(float)-exp.astype(float))/S
   assert exact and np.array_equal(raw[sa],raw[sb]),(mode,radius,style,err.max())
   v=raw.astype(float)/S;m0=quality(v);pd=N(v[pairs[:,0]]-v[pairs[:,1]]);shear=theta*rz[:,0]*6*t*(1-t)/(margin[k]-.002);rbound=float(rz[:,0].max())
   # |f'(g)| <=1.5 / width; entire source-space bounding cylinder.
   shearBound=theta*rbound*1.5/(margin[k]-.002)
   # Tighter radial bound for all transition points in source bbox.
   if dirs[k,0]<0:
    gz=max(dirs[k,1]*rz[:,1].min(),dirs[k,1]*rz[:,1].max());rb=(gz-low[k]-.001)/(-dirs[k,0]);shearBound=theta*min(rbound,max(rb,0))*1.5/(margin[k]-.002)
   row={'mode':mode,'coreRadiusMm':radius,'style':style,'direction':dirs[k].tolist(),'low':float(low[k]+.001),'high':float(hi[k]-.001),'marginMm':float(margin[k]),'analyticShearBound':float(shearBound),'analyticVertexMaxShear':float(shear.max()),'pairUpper':int((pd>2*dist+.0001).sum()),'pairLower':int((pd<.5*dist-.0001).sum()),'pairMaxOver':float(np.max(pd-2*dist,initial=0)),'fixedExact':exact,'maxPinErrorMm':float(err.max()),'shape':m0};p=D/f'axis-{mode}-{radius:g}-{style}1130.f32';p.write_bytes(raw.tobytes());row.update({'file':p.name,'sha':H(raw.tobytes())});rows.append(row);print(row,flush=True)
(D/'neutral-axis-field1130.json').write_text(json.dumps({'scope':__doc__,'thetaDeg':float(np.degrees(theta)),'rows':rows,'releaseReady':False},indent=2))
