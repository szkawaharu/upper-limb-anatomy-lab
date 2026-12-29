"""Experimental source-correspondence anatomical side targets and harmonic
sheet deformation for lat–serratus 87° witness region. Serratus is not closed;
nearest triangle side is a diagnostic, never penetration truth. Keep all
attachment pins/coincident seams, source rest sheet topology identical."""
import numpy as np,json,gzip,hashlib
from pathlib import Path
from scipy.sparse import coo_matrix,diags
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import spsolve
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
N=lambda x:np.linalg.norm(x,axis=-1);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
R=Path('research');D=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').reshape(-1,3);idx=read('sourceIndex');pins=idx[read('pins')];labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for lab,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(lab))[np.array(ids,int)].tolist())
fixed=np.asarray(sorted(fixed),int);S0=Path('/tmp/stock-native0700');r=json.load(open(S0/'receipt.json'));src=next(x for x in r['source']if x['id']=='v58Serratus')
def sr(k,dtype):
 f=src['files'][k];b=(S0/'reference'/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
Y=sr('rest','<f4').astype(float)/S;G=sr('faces','<u4');a=next(x for x in r['poses']if x['angle']==87)['files']['v58Serratus'];v=(S0/a['name']).read_bytes();assert H(v)==a['sha'];Q=np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/S
L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;orig=L.copy()
z=json.load(gzip.open(R/'20261230-0630/lat-serratus-endpoints0630.json.gz'));pairs=np.asarray(next(x for x in z['rows']if x['angle']==87)['newPairs'],int);nodes=np.unique(F[pairs[:,0]]);free=np.setdiff1d(nodes,fixed)
def poly(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));p.SetPoints(pts);ce=vtk.vtkCellArray();ce.SetCells(len(f),numpy_to_vtkIdTypeArray(np.c_[np.full(len(f),3),f].astype(np.int64).ravel(),deep=True));p.SetPolys(ce);return p
loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly(Q,G));loc.BuildLocator()
targets=[];records=[];maxcap=4.
for n in free:
 p0=L[n];q=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);dist=vtk.reference(0.);loc.FindClosestPoint(p0,q,ci,si,dist);k=int(ci);q=np.asarray(q);dst=Q[G[k]];ref=Y[G[k]];u=dst[1]-dst[0];v=dst[2]-dst[0];M=np.stack([u,v],axis=1);bc=np.linalg.lstsq(M,q-dst[0],rcond=None)[0];bary=np.r_[1-bc.sum(),bc];assert np.linalg.norm(bary@dst-q)<1e-5
 n0=np.cross(ref[1]-ref[0],ref[2]-ref[0]);n1=np.cross(u,v);n0=n0/max(N(n0),1e-24);n1=n1/max(N(n1),1e-24)
 rproj=float((X[n]-bary@ref)@n0);pproj=float((p0-q)@n1);sg=1. if rproj>=0 else -1.
 # Trusted only where rest side offset is nontrivial. Original free
 # vertex closest-face relation is a source-side hint, not a new pin.
 deficit=max(0.,.08-sg*pproj) if abs(rproj)>.1 else 0.
 shift=sg*n1*min(maxcap,deficit);targets.append(shift);records.append({'node':int(n),'sheet':int(labels[n]),'serratusFace':k,'restSideMm':rproj,'posedSideMm':pproj,'deficitMm':deficit})
targets=np.asarray(targets);print('targets n',len(free),'nonzero',int((N(targets)>0).sum()),'max',float(N(targets).max()),flush=True)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(X[E[:,1]]-X[E[:,0]]);Ae=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ab=E.T;Gph=coo_matrix((np.r_[Le,Le],(np.r_[ab[0],ab[1]],np.r_[ab[1],ab[0]])),shape=(len(X),len(X))).tocsr();seed=free[N(targets)>1e-8];dist=dijkstra(Gph,indices=seed,directed=False,min_only=True)
# Existing sheet geometry metrics. Use selected native charts, no need to
# change untouched component labels/triangles. Global signed volume per sheet.
V0={}
for k in [0,7,8,9]:
 f=F[(labels[F]==k).all(1)];c=X[np.flatnonzero(labels==k)].mean(0);a=X[f]-c;V0[k]=(f,c,float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6))
def metric(v):
 er=N(v[E[:,1]]-v[E[:,0]])/Le;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/Ae;vo={}
 for k,(f,c,vol)in V0.items():
  a=v[f]-c;vo[k]=float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6/vol)
 return er,ar,vo
be,ba,bv=metric(L);bad=lambda a:(a<.5)|(a>2);sev=lambda a:np.maximum(.5-a,0)+np.maximum(a-2,0)
print('base',int(bad(be).sum()),int(bad(ba).sum()),bv,flush=True)
res={'scope':__doc__,'baseline':{'edgesBad':int(bad(be).sum()),'facesBad':int(bad(ba).sum()),'volumes':bv},'targets':records,'rows':[],'releaseReady':False}
for radius in [8.,14.,22.]:
 ids=np.flatnonzero((dist<=radius)&~np.isin(np.arange(len(X)),fixed)&np.isin(np.arange(len(X)),idx));mv=np.full(len(X),-1,int);mv[ids]=np.arange(len(ids));a=mv[E[:,0]];b=mv[E[:,1]];w=1/np.maximum(Le,.05);rr=[];cc=[];vv=[]
 for k in [a,b]:
  ok=k>=0;rr.extend(k[ok]);cc.extend(k[ok]);vv.extend(w[ok])
 ok=(a>=0)&(b>=0);rr.extend(a[ok]);cc.extend(b[ok]);vv.extend(-w[ok]);rr.extend(b[ok]);cc.extend(a[ok]);vv.extend(-w[ok]);M=coo_matrix((vv,(rr,cc)),shape=(len(ids),len(ids))).tocsr()
 locidx=mv[free];ok=locidx>=0;weight=np.zeros(len(ids));weight[locidx[ok]]=1.;target=np.zeros((len(ids),3));target[locidx[ok]]=targets[ok];rhs=weight[:,None]*target
 for lam in [.2,1.,4.]:
  field=spsolve(lam*M+diags(weight+1e-5),rhs);assert np.isfinite(field).all();base=np.zeros_like(L);base[ids]=field;assert not base[fixed].any()
  trial={'radius':radius,'lambda':lam,'support':len(ids),'fullMaxMm':float(N(field).max()),'rows':[]}
  for scale in [.125,.25,.5,1.]:
   v=(L*S).astype('<f4');v[ids]=((L[ids]+scale*field)*S).astype('<f4');assert np.array_equal(v[fixed],(L[fixed]*S).astype('<f4'));v0=v.astype(float)/S;er,ar,vo=metric(v0);row={'scale':scale,'newEdge':int((bad(er)&~bad(be)).sum()),'newFace':int((bad(ar)&~bad(ba)).sum()),'worseEdge':int((sev(er)>sev(be)+1e-9).sum()),'worseFace':int((sev(ar)>sev(ba)+1e-9).sum()),'volumes':vo,'maxMoveMm':float(N(v0-L).max())}
   # Keep compact candidate for independent exact collision and possible
   # local shape repair, never mark untested shape/contact as accepted.
   file=D/f'lat-nearest-r{int(radius)}-l{lam:g}-s{scale:g}0700.npz';np.savez_compressed(file,index=ids.astype('<u4'),position=v[ids]);row['file']=file.name;row['sha']=H(file.read_bytes());trial['rows'].append(row);print(radius,lam,row,flush=True)
  res['rows'].append(trial);(D/'lat-nearest-side0700.json').write_text(json.dumps(res,indent=2))
