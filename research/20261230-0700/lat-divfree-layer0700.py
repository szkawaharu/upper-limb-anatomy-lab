"""Source-oriented coherent sheet separation through compact analytic
divergence-free velocity fields. Fit on actual rest-derived witness region,
keep original owner pins and all seam-coincident nodes fixed. RK4 flow
at posed 87°, numeric shape/volume/contact screening not certification."""
import numpy as np,json,gzip,hashlib
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import dijkstra
from scipy.sparse import coo_matrix
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research');D=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').reshape(-1,3);idx=read('sourceIndex');pins=idx[read('pins')];labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for lab,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(lab))[np.array(ids,int)].tolist())
fixed=np.asarray(sorted(fixed),int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;z=np.load(D/'lat-contact-rest-aligned0700.npz');pairs=z['pairs'];fi=F[pairs[:,0]];nodes=np.unique(fi)
r=json.load(open(D/'lat-sheet-direction0700.json'));picked=next(x['picked']for x in r['trials']if x['maxamp']==3. and x['taper']==10)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(X[E[:,1]]-X[E[:,0]]);Ae=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));f0,f1=E.T;graph=coo_matrix((np.r_[Le,Le],(np.r_[f0,f1],np.r_[f1,f0])),shape=(len(X),len(X))).tocsr();fixedDist=dijkstra(graph,indices=fixed,directed=False,min_only=True)
def sm(t):t=np.clip(t,0,1);return t*t*(3-2*t)
V0={}
for k in [0,7,8,9]:
 f=F[(labels[F]==k).all(1)];cc=X[np.flatnonzero(labels==k)].mean(0);q=X[f]-cc;V0[k]=(f,cc,float(np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6))
def metric(v):
 er=N(v[E[:,1]]-v[E[:,0]])/Le;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/Ae;vol={}
 for k,(f,cc,v0)in V0.items():
  a=v[f]-cc;vol[k]=float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6/v0)
 return {'edgeBad':int(((er<.5)|(er>2)).sum()),'faceBad':int(((ar<.5)|(ar>2)).sum()),'volume':vol,'edgeRange':[float(er.min()),float(er.max())],'faceRange':[float(ar.min()),float(ar.max())]}
def kernel(Q,c,r):
 x=Q-c;s=(x*x).sum(1)/r**2;w=np.maximum(1-s,0);phi=w**3;g=-6*w[:,None]**2*x/r**2;sc=(g*x).sum(1);return (phi+.5*sc)[:,None,None]*np.eye(3)[None]-.5*x[:,:,None]*g[:,None,:]
def velocity(Q,cen,rad,coef):
 v=np.zeros_like(Q)
 for c,r,u in zip(cen,rad,coef):
  x=Q-c;s=(x*x).sum(1)/r**2;i=np.flatnonzero(s<1)
  if len(i):
   xx=x[i];w=1-s[i];gg=-6*w[:,None]**2*xx/r**2;v[i]+=(w**3+.5*(gg*xx).sum(1))[:,None]*u-.5*xx*(gg@u)[:,None]
 return v
def integrate(Q,cen,rad,coef,amp,steps=12):
 y=Q.copy();h=amp/steps
 for _ in range(steps):
  a=velocity(y,cen,rad,coef);b=velocity(y+h*a*.5,cen,rad,coef);c=velocity(y+h*b*.5,cen,rad,coef);d=velocity(y+h*c,cen,rad,coef);y+=h/6*(a+2*b+2*c+d)
 return y
def select(P,eligible,spacing,pd):
 ii=[int(eligible[np.argmax(pd[eligible])])];d=np.full(len(eligible),np.inf)
 while True:
  d=np.minimum(d,N(P[eligible]-P[ii[-1]]));j=int(np.argmax(d))
  if d[j]<spacing:break
  ii.append(int(eligible[j]))
 return np.array(ii)
base=metric(L);print('base',base)
result={'scope':__doc__,'baseMetrics':base,'pickedDirection':picked,'trials':[],'releaseReady':False}
for spacing,radMax,lam in [(8.,25.,.5),(10.,30.,.3),(12.,30.,.1)]:
 flows=[];records=[]
 for x in picked:
  k=x['sheet'];ns=nodes[labels[nodes]==k];ns=np.setdiff1d(ns,fixed);pts=L[ns];fix=fixed[labels[fixed]==k];assert len(fix)>0;pd=cKDTree(L[fix]).query(pts)[0];elig=np.flatnonzero(pd>=3.5);sel=select(pts,elig,spacing,pd);cen=pts[sel];rad=np.minimum(pd[sel]*.9,radMax);assert np.all(rad>0)
  # Fit to contact witness vertices. Source-oriented picked direction
  # otherwise coherent across same material sheet; weight low near fixed.
  target=np.asarray(x['direction'])*x['amp']*sm(fixedDist[ns]/10)[:,None];B=np.concatenate([kernel(pts,c,r)for c,r in zip(cen,rad)],axis=2).reshape(len(pts)*3,-1)
  coef=np.linalg.solve(B.T@B+np.diag(np.repeat(lam/rad**2,3)),B.T@target.ravel()).reshape(-1,3)
  assert float(N(velocity(L[fix],cen,rad,coef)).max(initial=0))==0
  vi=np.flatnonzero(labels==k);# union support via per center, no large N×K memory
  active=np.zeros(len(vi),bool)
  for c,r in zip(cen,rad):active|=N(L[vi]-c)<r
  active=vi[active];assert not np.isin(active,fixed).any()
  flow=velocity(pts,cen,rad,coef)
  rows={'sheet':k,'centers':len(cen),'minRadius':float(rad.min()),'maxRadius':float(rad.max()),'active':len(active),'maxCoef':float(N(coef).max()),'medianTargetResidualMm':float(np.median(N(flow-target))),'medianTargetMm':float(np.median(N(target)))}
  records.append(rows);flows.append((k,active,cen,rad,coef));print(spacing,rows,flush=True)
 trial={'spacing':spacing,'radiusMax':radMax,'regularization':lam,'sheets':records,'rows':[]}
 for amp in [.25,.5,.75,1.]:
  v=L.copy()
  for k,active,cen,rad,coef in flows:v[active]=integrate(L[active],cen,rad,coef,amp,12)
  raw=(v*S).astype('<f4');assert np.array_equal(raw[fixed],(L[fixed]*S).astype('<f4'));v0=raw.astype(float)/S;ids=np.flatnonzero((raw!=(L*S).astype('<f4')).any(1));row=metric(v0);row.update({'amp':amp,'maxMoveMm':float(N(v0-L).max()),'support':len(ids)})
  f=D/f'lat-divfree-sp{spacing:g}-a{amp:g}0700.npz';np.savez_compressed(f,index=ids.astype('<u4'),position=raw[ids]);row.update({'file':f.name,'sha':H(f.read_bytes())});trial['rows'].append(row);print(spacing,row,flush=True)
 result['trials'].append(trial);(D/'lat-divfree-layer0700.json').write_text(json.dumps(result,indent=2))
