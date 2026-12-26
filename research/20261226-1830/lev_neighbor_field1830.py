"""60° static levator pilot: source-nearest upper-trapezius deformation as a
coherent soft target for adjacent free vertices, with hard original attachment
and cervical constraints. Screen shape, source-relative samples and cross
triangles. Not full native/continuous or device acceptance."""
from p90_lev_cap_arap1730 import *
from scipy.sparse.linalg import splu
import vtk,struct,subprocess
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
O=P('recovery1226-1830/work');T=P('recovery1226-1730/work');D=O/'p90-stock-comparison'
# Base is the previous exact ARAP static screen; do not silently adopt it.
lev=LevChart(T/'1730-p90-lev-high-cap-0.5-0.025.npz');trap=PecChart(T/'1730-p90-trap-0-60-joined.npz');st=1920;assert np.array_equal(lev.X,X)and np.array_equal(lev.F,F)and np.array_equal(lev.C,C)
baseQ=lev.world(st).copy();trapQ=trap.world(st)
# Exact source nearest surface cell and barycentric location, independent of posed shape.
pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(trap.X),deep=True));cells=vtk.vtkCellArray(); ar=np.c_[np.full(len(trap.F),3),trap.F].astype(np.int64);cells.SetCells(len(ar),numpy_to_vtkIdTypeArray(ar.ravel(),deep=True));pd=vtk.vtkPolyData();pd.SetPoints(pts);pd.SetPolys(cells);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(pd);loc.BuildLocator()
nearids=np.flatnonzero(~fixed);dist=np.full(len(X),np.inf);target=baseQ.copy();triids=np.full(len(X),-1,int);bary=np.zeros((len(X),3))
for i in nearids:
 p=[0.,0.,0.];cellid=vtk.reference(0);subid=vtk.reference(0);d2=vtk.reference(0.);loc.FindClosestPoint(X[i],p,cellid,subid,d2);j=int(cellid);tri=trap.X[trap.F[j]];a=tri[1]-tri[0];b=tri[2]-tri[0];A=np.stack([a,b],axis=1);z=np.linalg.lstsq(A,np.array(p)-tri[0],rcond=None)[0];bc=np.r_[1-z.sum(),z];assert np.linalg.norm(bc@tri-p)<1e-7 and bc.min()>-1e-6
 dist[i]=float(d2)**.5;triids[i]=j;bary[i]=bc;target[i]=X[i]+bc@(trapQ[trap.F[j]]-tri)
# Reuse exact source local shape-safe corrective iteration, without executing
# earlier multi-pose runner or changing its accepted inputs.
src=P('recovery1226-1730/work/p90_lev_high_cap1730.py').read_text();exec(compile(src[src.index('def safe('):src.index('def arap_pose(')],'local_shape','exec'))
# c.atlas() from lev ator: sampled contact on all bones for screening.
allbones,_,_=lev.atlas();R0,p0,rest0,_=poses(st,True)
def localcoord(q,k):return R0[k].inv().apply(q-p0[k])+rest0[k] if k in ['clavicle','scapula','humerus'] else q
pre={k:np.maximum(-query(b,X),0)for k,b in allbones.items()}
def bonefull(q):
 out={}
 for k,b in allbones.items():
  dep=np.maximum(-query(b,localcoord(q,k)),0)-pre[k];out[k]={'count':int((dep>.1).sum()),'max':float(dep.max(initial=0))}
 return out
# same triangle indexing for native lev and stock reference
s0=P('recovery1226-1730/work/lev_high_mutual1730.py').read_text();a=s0.index("src=P('recovery2230");b=s0.index('base,un=actual(');exec(compile(s0[a:b],'cross_guard','exec'))
ref=J(D/'receipt.json');r=next(x for x in ref['rows']if x['angle']==60);m=r['files']['v58Levator']['positions'];p=D/m['name'];assert H(p)==m['SHA'];stock=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s
reference,unc=actual(trap.X,X,trap.F,F);stockHits,unc2=actual(trapQ,stock,trap.F,F);oldHits,unc3=actual(trapQ,baseQ,trap.F,F)
area=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))*.5
def link(h):
 a={j for i,j in h};return dict(pairs=len(h),sourceNew=len(h-reference),neighborFaces=len(a),neighborAreaMm2=float(area[list(a)].sum()))
print('SOURCE/STOCK/BASE',link(reference),link(stockHits),link(oldHits),flush=True)
rows=[];best=None;hard=fixed|(clear<=.5);ids=np.flatnonzero(~hard);ip=np.flatnonzero(hard);near=np.clip((6-clear)/6,0,1);rw=(.02+.3*near**2)*sums
for radius,wgt,capmm in [(3,.1,1),(5,.1,1),(5,.2,2),(8,.15,2),(5,.5,3)]:
 scale=np.clip((radius-dist)/radius,0,1);scale=scale*scale*(3-2*scale);scale*=np.clip((clear-.8)/2.5,0,1);scale[hard]=0;d=target-baseQ;d*=np.minimum(1,capmm/np.maximum(N(d),1e-12))[:,None];goal=baseQ+d;tw=wgt*scale*sums
 mat=Lap+diags(rw+tw);lu=splu(mat[ids][:,ids].tocsc());rhs=-(mat[ids][:,ip]@baseQ[ip]);q=baseQ.copy();baseEdge=baseQ[ii]-baseQ[jj];bPin=baseQ[hard].copy()
 # local rotations of the prior static candidate preserve its relative shape.
 for it in range(5):
  d=q[ii]-q[jj];outer=baseEdge[:,:,None]*d[:,None,:]*w[:,None,None];S=np.zeros((n,3,3));np.add.at(S,ii,outer);np.add.at(S,jj,outer);U,_,V=np.linalg.svd(S);Rot=V.transpose(0,2,1)@U.transpose(0,2,1);sg=np.linalg.det(Rot)<0;V[sg,-1,:]*=-1;Rot=V.transpose(0,2,1)@U.transpose(0,2,1)
  t=(np.einsum('eij,ej->ei',Rot[ii],baseEdge)+np.einsum('eij,ej->ei',Rot[jj],baseEdge))*(w[:,None]*.5);bb=np.zeros_like(q);np.add.at(bb,ii,t);np.add.at(bb,jj,-t);q[ids]=lu.solve(bb[ids]+rhs+rw[ids,None]*baseQ[ids]+tw[ids,None]*goal[ids])
  for k in names:
   b=allbones[k];dep=np.maximum(-query(b,q),0)-pre[k];j=np.flatnonzero((dep>.035)&~hard)
   if len(j):q[j]+=b.grad(q[j])*np.minimum(.15,dep[j]-.025)[:,None]
 assert np.array_equal(q[hard],bPin)
 q=local_repair(q);q[fixed]=baseQ[fixed];q[~fixed]=(q[~fixed]*s).astype('<f4').astype(float)/s
 ss=score(q);bs=bonefull(q);actualHits,u=actual(trapQ,q,trap.F,F);row=dict(radius=radius,weight=wgt,capMm=capmm,targetVertices=int((scale>0).sum()),maxMoveMm=float(N(q-baseQ).max()),shape=ss,bones=bs,hit=link(actualHits),addVsStock=len(actualHits-stockHits),removeVsStock=len(stockHits-actualHits),addVsBase=len(actualHits-oldHits),removeVsBase=len(oldHits-actualHits),uncertain=len(u))
 row['staticScreen']=bool(not ss['areaBad']and not ss['edgeBad']and .95<=ss['volume']<=1.05 and not any(x['count']for x in bs.values()) and not len(u))
 rows.append(row);print({k:v for k,v in row.items()if k!='bones'},flush=True)
 if row['staticScreen'] and row['hit']['neighborAreaMm2']<link(stockHits)['neighborAreaMm2'] and (best is None or row['hit']['neighborAreaMm2']<best[0]['hit']['neighborAreaMm2']):
  best=(row,q.copy())
 (O/'1830-lev-neighbor-field-screen.json').write_text(json.dumps(dict(scope=__doc__,source={'lev':H(lev.path),'trap':H(trap.path),'stock':H(p)},reference=link(reference),stock=link(stockHits),base=link(oldHits),rows=rows),indent=2))
if best:
 row,q=best;out=O/'1830-lev-neighbor-field-pilot.npz';np.savez_compressed(out,rest=X,sourceFaces=F,classes=C,anglesDeg=np.array([60.]),nodesWorldFloat32=np.stack([(q*s).astype('<f4')]));print('PILOT ONLY',H(out),row['hit'],flush=True)
else:print('no candidate meets static and improvement target',flush=True)
