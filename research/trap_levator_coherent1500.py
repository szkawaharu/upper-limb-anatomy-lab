"""Research-only local free-surface correction for actual trapezius/levator contact.
Original attachments and source coordinates retained. No anatomical or release approval."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
H=lambda b:hashlib.sha256(b).hexdigest()
O=P('test-results/v077-trap-levator-coherent1500');O.mkdir(parents=True,exist_ok=True)
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
def topology(X,F):
 e=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);u,c=np.unique(e,axis=0,return_counts=True)
 p=X-X.mean(0);vol=float(np.einsum('ij,ij->i',p[F[:,0]],np.cross(p[F[:,1]],p[F[:,2]])).sum()/6)
 return {'vertices':len(X),'faces':len(F),'boundaryEdges':int((c==1).sum()),'nonmanifoldEdges':int((c>2).sum()),'signedVolumeMm3':vol}
class Surface:
 def __init__(self,X,F):
  self.X=X;self.F=F;self.tri=X[F];p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));cells=vtk.vtkCellArray()
  conn=np.ascontiguousarray(np.c_[np.full(len(F),3),F].astype(np.int64)).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(conn,deep=True));poly=vtk.vtkPolyData();poly.SetPoints(p);poly.SetPolys(cells)
  self.poly=poly;self.loc=vtk.vtkStaticCellLocator();self.loc.SetDataSet(poly);self.loc.BuildLocator();self.imp=vtk.vtkImplicitPolyDataDistance();self.imp.SetInput(poly)
 def distance(self,Q):
  signed=np.empty(len(Q));ids=np.empty(len(Q),int);nearest=np.empty_like(Q)
  for i,x in enumerate(Q):
   p=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);d=vtk.reference(0.);self.loc.FindClosestPoint(x,p,ci,si,d);nearest[i]=p;ids[i]=int(ci);signed[i]=self.imp.EvaluateFunction(x)
  return signed,ids,nearest
 def winding(self,p):
  a,b,c=(self.tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
  return float(np.arctan2(num,den).sum()/(2*np.pi))
def samples(X,F,C):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 return np.concatenate([X,X[E].mean(1),X[F].mean(1)]),np.r_[C,C[E].all(1),C[F].all(1)],E

D=next(x.parent for x in P('/tmp/depth1500').rglob('receipt.json'));rr=json.load(open(D/'receipt.json'));assert rr['closedTrap'] and rr['poseWindingAgree']==rr['witnessCount']==128
q=np.load(D/'depth-diagnostic.npz');T=q['trapRestMm'];X=q['trapPoseMm'];F=q['trapFaces'];fixed=q['trapFixed'];Q=q['posedMm'];Q0=q['sourceMm'];old=q['poseSigned'];rest=q['restSigned'];idx=q['nearestTrapFace'];lf=q['fixedLevator']
a=np.maximum(-rest,0);b=np.maximum(-old,0);delta=b-a;bad=np.flatnonzero(delta>.1)
assert len(bad)==2664 and fixed.dtype==bool
N=lambda x:np.linalg.norm(x,axis=-1)
# Target vectors point from exact nearest trapezius surface toward actual
# levator witness; average on coarse ambient cells before interpolation. Unlike
# per-vertex normals this is one coherent field, so adjacent normals do not
# directly cause opposing motions. Existing fixed points are held unchanged.
from scipy.spatial import cKDTree
signed,nearestFace,nearest=Surface(X,F).distance(Q[bad])
assert np.max(abs(signed-old[bad]))<1e-8 and np.array_equal(nearestFace,idx[bad])
inward=Q[bad]-nearest;length=N(inward);assert (length>0).all()
target=inward/length[:,None]*delta[bad,None]
def bins(size):
 key=np.floor(nearest/size).astype(int);_,m=np.unique(key,axis=0,return_inverse=True)
 n=len(np.unique(m));w=delta[bad];counts=np.bincount(m,weights=w,minlength=n);center=np.zeros((n,3));vec=np.zeros((n,3))
 np.add.at(center,m,nearest*w[:,None]);np.add.at(vec,m,target*w[:,None])
 return center/counts[:,None],vec/counts[:,None]
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
edge=N(X[E[:,1]]-X[E[:,0]])
cross=lambda Y:np.cross(Y[F[:,1]]-Y[F[:,0]],Y[F[:,2]]-Y[F[:,0]])
n=cross(X);normals=np.zeros_like(X)
for j in range(3):np.add.at(normals,F[:,j],n)
nv=N(normals)
pinTree=cKDTree(X[fixed]);dp=pinTree.query(X)[0]
def taper(x):
 x=np.clip(x,0,1);return x*x*(3-2*x)
def vector_field(sigma,binSize):
 center,vec=bins(binSize);tree=cKDTree(center);k=min(64,len(center));d,j=tree.query(X,k=k)
 w=np.exp(-.5*(d/sigma)**2)
 # A background zero vector gives a smooth decaying exterior support.
 val=(w[:,:,None]*vec[j]).sum(1)/(w.sum(1)[:,None]+.35)
 val*=taper(dp/5.)[:,None]
 val[fixed|(nv==0)]=0
 return val,len(center)
# Compare metrics to same exact source and unmodified actual pose.
ar0=N(cross(T));ar1=N(cross(X));e0=N(T[E[:,1]]-T[E[:,0]]);e1=edge
areaValid=ar0>0;edgeValid=e0>0;normalValid=N(n)>0
def shape(Y):
 ar=N(cross(Y))[areaValid]/ar0[areaValid];er=N(Y[E[:,1]]-Y[E[:,0]])[edgeValid]/e0[edgeValid]
 return {'areaBandOut':int(((ar<.5)|(ar>2)).sum()),'edgeBandOut':int(((er<.5)|(er>2)).sum()),'normalReversalVsBase':int((np.einsum('ij,ij->i',cross(Y),n)[normalValid]<=0).sum()),'sourceZeroArea':int((~areaValid).sum()),'sourceZeroEdge':int((~edgeValid).sum()),'baseZeroNormal':int((nv==0).sum()),'volumeMm3':topology(Y,F)['signedVolumeMm3']}
base=shape(X);print('LEV_COHERENT_BASE',json.dumps({'shape':base,'affectedFixedLevator':int(lf[bad].sum()),'fixedTrapVertices':int(fixed.sum()),'depthQuantileMm':np.quantile(delta[bad],[0,.1,.5,.9,1]).tolist()}),flush=True)
rows=[]
# Only a local free-side coherent inward deformation. Seed amplitudes come from
# measured extra penetration, not a global shrink or pin displacement.
for radius in [2.5,4.,6.]:
 field,centers=vector_field(radius,2.)
 for strength in [.75,1.,1.5]:
  Y=X+strength*field;Y[fixed]=X[fixed]
  assert np.array_equal(Y[fixed],X[fixed])
  Y=(Y*.00555).astype('<f4').astype(float)/.00555;Y[fixed]=X[fixed]
  pos,_,_=Surface(Y,F).distance(Q);dep=np.maximum(-pos,0);extra=dep-a;worse=dep-b;row={'sigmaMm':radius,'centers':centers,'strength':strength,'pinsExact':True,'changedVertices':int((N(Y-X)>1e-8).sum()),'maxMoveMm':float(N(Y-X).max()),'remainingExtraOver.1':int((extra>.1).sum()),'fixedLevatorRemaining':int((lf&(extra>.1)).sum()),'maxAdditionalDepthMm':float(max(extra.max(),0)),'newWorseOver.1':int((worse>.1).sum()),'maxWorseMm':float(max(worse.max(),0)),'shape':shape(Y)}
  row['passesTarget']=row['remainingExtraOver.1']==0 and row['newWorseOver.1']==0 and row['shape']['areaBandOut']<=base['areaBandOut'] and row['shape']['edgeBandOut']<=base['edgeBandOut'] and row['shape']['normalReversalVsBase']==0
  rows.append(row);print('LEV_RELIEF_RESULT',json.dumps(row),flush=True)
  p=O/(f'candidate-r{radius}-s{strength}.npz');np.savez_compressed(p,positionsMm=Y,faces=F,fixed=fixed);row['sha256']=H(p.read_bytes());row['name']=p.name
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'baseline':base,'rows':rows,'releaseReady':False},indent=2))
