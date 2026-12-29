"""Research-only local free-surface correction for actual trapezius/levator contact.
Original attachments and source coordinates retained. No anatomical or release approval."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
H=lambda b:hashlib.sha256(b).hexdigest()
O=P('test-results/v077-trap-levator-iterate1500');O.mkdir(parents=True,exist_ok=True)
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
# Iterated smooth field with line search against exact previous and original
# surface. Each trial is independently measured; rejected trials are never
# used as the next state. No claim about independent other muscle/bone gates.
from scipy.spatial import cKDTree
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
edge=N(X[E[:,1]]-X[E[:,0]])
cross=lambda Y:np.cross(Y[F[:,1]]-Y[F[:,0]],Y[F[:,2]]-Y[F[:,0]])
n=cross(X);normals=np.zeros_like(X)
for j in range(3):np.add.at(normals,F[:,j],n)
nv=N(normals)
def taper(x):
 x=np.clip(x,0,1);return x*x*(3-2*x)
def vector_field(Y,dep,sigma,binSize):
 bad=np.flatnonzero(dep-a>.1)
 ss,_,nearest=Surface(Y,F).distance(Q[bad])
 assert np.max(abs(np.maximum(-ss,0)-dep[bad]))<1e-7
 inward=Q[bad]-nearest;length=N(inward)
 w=dep[bad]-a[bad];target=inward/np.maximum(length[:,None],1e-15)*w[:,None]
 key=np.floor(nearest/binSize).astype(int);_,m=np.unique(key,axis=0,return_inverse=True)
 nc=len(np.unique(m));counts=np.bincount(m,weights=w,minlength=nc);center=np.zeros((nc,3));vec=np.zeros((nc,3))
 np.add.at(center,m,nearest*w[:,None]);np.add.at(vec,m,target*w[:,None]);center/=counts[:,None];vec/=counts[:,None]
 tree=cKDTree(center);k=min(64,len(center));d,j=tree.query(Y,k=k)
 if k==1:d=d[:,None];j=j[:,None]
 wt=np.exp(-.5*(d/sigma)**2)
 val=(wt[:,:,None]*vec[j]).sum(1)/(wt.sum(1)[:,None]+.35)
 dp=cKDTree(Y[fixed]).query(Y)[0];val*=taper(dp/5.)[:,None]
 val[fixed|(nv==0)]=0
 return val,nc
# Compare metrics to same exact source and unmodified actual pose.
ar0=N(cross(T));ar1=N(cross(X));e0=N(T[E[:,1]]-T[E[:,0]]);e1=edge
areaValid=ar0>0;edgeValid=e0>0;normalValid=N(n)>0
def shape(Y):
 ar=N(cross(Y))[areaValid]/ar0[areaValid];er=N(Y[E[:,1]]-Y[E[:,0]])[edgeValid]/e0[edgeValid]
 return {'areaBandOut':int(((ar<.5)|(ar>2)).sum()),'edgeBandOut':int(((er<.5)|(er>2)).sum()),'normalReversalVsBase':int((np.einsum('ij,ij->i',cross(Y),n)[normalValid]<=0).sum()),'sourceZeroArea':int((~areaValid).sum()),'sourceZeroEdge':int((~edgeValid).sum()),'baseZeroNormal':int((nv==0).sum()),'volumeMm3':topology(Y,F)['signedVolumeMm3']}
base=shape(X)
C=next(x.parent for x in P('/tmp/coherent1500').rglob('receipt.json'));record=json.load(open(C/'receipt.json'));start=next(x for x in record['rows']if x['sigmaMm']==4. and x['strength']==1.5)
p=C/start['name'];assert H(p.read_bytes())==start['sha256'];z=np.load(p);Y=z['positionsMm'];assert np.array_equal(z['faces'],F) and np.array_equal(Y[fixed],X[fixed])
de=np.maximum(-Surface(Y,F).distance(Q)[0],0);assert int((de-a>.1).sum())==702
def stat(Y,dep):
 return {'remainingExtraOver.1':int((dep-a>.1).sum()),'fixedLevatorRemaining':int((lf&(dep-a>.1)).sum()),'maxAdditionalMm':float(max((dep-a).max(),0)),'newWorseBaselineOver.1':int((dep-b>.1).sum()),'maxWorseBaselineMm':float(max((dep-b).max(),0)),'maxMoveMm':float(N(Y-X).max()),'shape':shape(Y)}
current=stat(Y,de);print('LEV_ITER_START',json.dumps(current),flush=True)
rows=[]
for iteration in range(1,7):
 trials=[]
 if current['remainingExtraOver.1']==0:break
 for sigma in [3.,4.5]:
  field,nc=vector_field(Y,de,sigma,1.5)
  for strength in [.5,1.,1.5]:
   Z=Y+strength*field;Z[fixed]=X[fixed];Z=(Z*.00555).astype('<f4').astype(float)/.00555;Z[fixed]=X[fixed]
   Dp=np.maximum(-Surface(Z,F).distance(Q)[0],0);row=stat(Z,Dp);row.update({'iteration':iteration,'sigmaMm':sigma,'strength':strength,'centers':nc,'newWorsePrevOver.1':int((Dp-de>.1).sum()),'maxWorsePrevMm':float(max((Dp-de).max(),0))})
   valid=row['remainingExtraOver.1']<current['remainingExtraOver.1'] and row['maxAdditionalMm']<=current['maxAdditionalMm']+1e-8 and row['newWorseBaselineOver.1']==0 and row['newWorsePrevOver.1']==0 and row['shape']['areaBandOut']<=base['areaBandOut'] and row['shape']['edgeBandOut']<=base['edgeBandOut'] and row['shape']['normalReversalVsBase']==0
   row['acceptedForLineSearch']=bool(valid)
   print('LEV_ITER_TRIAL',json.dumps(row),flush=True);trials.append((row,Z,Dp))
 ok=[t for t in trials if t[0]['acceptedForLineSearch']]
 if not ok:
  rows.append({'iteration':iteration,'accepted':None,'trials':[t[0]for t in trials]});break
 selected=min(ok,key=lambda t:(t[0]['remainingExtraOver.1'],t[0]['maxAdditionalMm'],t[0]['maxMoveMm']))
 current,Y,de=selected;print('LEV_ITER_ACCEPT',json.dumps(current),flush=True)
 assert np.array_equal(Y[fixed],X[fixed]);p=O/('best-step-'+str(iteration)+'.npz');np.savez_compressed(p,positionsMm=Y,faces=F,fixed=fixed);current['name']=p.name;current['sha256']=H(p.read_bytes());rows.append({'iteration':iteration,'accepted':current,'trials':[t[0]for t in trials]})
 (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'baseline':base,'rows':rows,'last':current,'releaseReady':False},indent=2))
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'baseline':base,'rows':rows,'last':current,'releaseReady':False},indent=2))
